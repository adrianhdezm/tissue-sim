//! Extension points of the engine, after the simulation objects of CompuCell3D
//! (Cickovski et al., *IEEE/ACM TCBB* **2**, 273 (2005), §4 and Fig. 3).
//!
//! | CompuCell3D | Runs | Here |
//! |---|---|---|
//! | Energy function | every attempt | [`terms::EnergyTerm`] ([`terms::Term`]) |
//! | (domain restriction) | every attempt | [`terms::Constraint`] |
//! | Cell-change watcher | every accepted copy | [`watchers::CellWatcher`] ([`watchers::Trackers`]) |
//! | Steppable | every MCS | [`steppables::Steppable`] ([`steppables::Step`]) |
//! | Stepper | every attempt | not used: structural changes happen only between MCS |
//! | Plugin | — | a project block that switches parts on (e.g. `morphogenesis`, `surface_constraint`) |
//!
//! A [`Model`] exists only when a project enables an extension. Without one, the
//! simulation runs the plain attempt of `monte_carlo`, which the compiler builds without
//! any of these hooks; plain projects therefore run exactly the code they ran before the
//! extension points existed.
//!
//! # Order
//!
//! * In an attempt: core ΔH (adhesion, area), then the constraints in list order (the
//!   first refusal ends the attempt), then the terms' ΔH added in list order.
//! * After an accepted copy: every watcher, then the lattice write.
//! * At every whole MCS of the run (never during equilibration or the annealing of a
//!   measured copy): the step counter, then the steppables in list order.

pub(crate) mod act;
pub(crate) mod fields;
pub(crate) mod motility;
pub(crate) mod steppables;
pub(crate) mod terms;
pub(crate) mod turnover;
pub(crate) mod watchers;

use crate::cell::{CellId, CellType, Cells};
use crate::config::SimulationConfig;
use crate::lattice::Lattice;
use crate::monte_carlo::{Coupling, SimRng, State};
use crate::morphogenesis::{
    Axis, GradientConfig, GradientOrigin, MorphogenesisConfig, MorphogenesisMeasurements,
};
use crate::neighborhood::Boundaries;
use crate::reaction_diffusion::ReactionDiffusion;

use steppables::{CellEditor, Condition, FieldRef, RandomTransition, Step, Steppable, Transition};
use terms::{Constraint, EnergyTerm, Term};
use watchers::{CentreTracker, ContactTracker, LinkTracker, SurfaceTracker, Trackers};

/// State shared by the parts of a model: geometry, domain, fields and per-cell
/// bookkeeping. Parts communicate only through it.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct World {
    pub axis: Axis,
    pub boundary: Boundaries,
    /// Whether the lattice is hexagonal, so that face neighbours alternate by row.
    pub hex: bool,
    pub target_areas: [u32; CellType::MAX],
    /// Lateral coordinate of every site (empty without morphogenesis).
    pub lateral: Vec<u32>,
    /// Distal distance of every site (empty without morphogenesis).
    pub distal: Vec<u32>,
    /// Transverse coordinate of every site (empty in 2D and without morphogenesis).
    pub transverse: Vec<u32>,
    pub domain_length: f64,
    pub limit: u32,
    /// Domain length added by the density trigger.
    pub triggered_length: f64,
    /// Cells do not divide before this step (density trigger).
    pub division_pause_until: u64,
    pub rd: Option<ReactionDiffusion>,
    /// SAM per site (empty without `sam`).
    pub sam: Vec<f64>,
    /// Accumulated growth of each cell's target area, indexed by cell id.
    pub growth: Vec<f64>,
    /// Steps done (= MCS since t = 0).
    pub steps: u64,
    pub divisions: u64,
    /// Type changes made by the cell-type map.
    pub differentiations: u64,
    /// Prescribed fields (empty without `gradients`).
    pub gradients: Vec<GradientConfig>,
    /// Target volume of each cell, by id (empty without `volume_constraint`).
    pub volume_target: Vec<f64>,
    /// Target surface of each cell, by id (empty unless the surface has per-cell targets).
    pub surface_target: Vec<f64>,
    /// Cells that turned into a dying type.
    pub deaths: u64,
    /// Type changes made by `apoptosis`.
    pub apoptoses: u64,
    /// Diffusing fields (empty without `fields`).
    pub fields: Vec<fields::Field>,
    /// Type changes made by `cell_behaviour`.
    pub transitions: u64,
    /// Target surface per type, for the per-cell surface targets.
    pub surface_base: [f64; CellType::MAX],
    /// Factor k per type of `surface_constraint.from_volume` (0: not set): a cell's
    /// target surface is k·√(target volume) whenever its target volume changes.
    pub surface_from_volume: [f64; CellType::MAX],
    /// How much surface one face bond is worth ([`Geometry::surface_factor`]): 1 on a
    /// square lattice, 0.620 on a hexagonal one.
    pub surface_factor: f64,
    /// Linked cells of every cell, by id, in ascending order (empty without `links`).
    pub links: Vec<Vec<u32>>,
    /// Links removed for being too long.
    pub ruptured_links: u64,
    /// Persistent motility and stop signals (`None` without `persistence`).
    pub polarity: Option<motility::Polarity>,
    /// Actin bundles (`None` without `dendrites`).
    pub dendrites: Option<motility::Dendrites>,
    /// Chemotactic sensitivity (`None` without `desensitization`).
    pub sensitivity: Option<turnover::Sensitivity>,
    /// Cell turnover (`None` without `turnover`).
    pub turnover: Option<turnover::Turnover>,
    /// Site activities read from a checkpoint, moved into their watcher when it is built
    /// (empty otherwise).
    pub pending_activity: Vec<u16>,
    /// Division volume of each cell, by id (empty without `proliferation`).
    pub division_volume: Vec<f64>,
}

impl World {
    /// Resets a cell's real targets to the base values of type `t`.
    pub fn reset_targets_of(&mut self, id: CellId, t: CellType) {
        if let Some(v) = self.volume_target.get_mut(id.index()) {
            *v = self.target_areas[t.index()] as f64;
        }
        if let Some(v) = self.surface_target.get_mut(id.index()) {
            *v = self.surface_base[t.index()];
        }
        self.surface_from_target(id, t);
    }

    /// Sets a cell's target surface from its target volume, for the types that have a
    /// `from_volume` factor (nothing otherwise).
    pub fn surface_from_target(&mut self, id: CellId, t: CellType) {
        let k = self.surface_from_volume[t.index()];
        if k <= 0.0 {
            return;
        }
        let volume = self.volume_target.get(id.index()).copied().unwrap_or(0.0);
        if let Some(v) = self.surface_target.get_mut(id.index()) {
            *v = k * volume.max(0.0).sqrt();
        }
    }

    /// Value of gradient `g` at site `s`.
    #[inline]
    pub fn gradient_at(&self, g: usize, s: usize) -> f64 {
        let gradient = &self.gradients[g];
        let d = self.distal[s] as f64;
        let position = match gradient.origin {
            GradientOrigin::Base => d,
            GradientOrigin::Tip => self.domain_length - d,
        };
        gradient.value(position)
    }

    /// Transverse coordinate of site `s` (0 in 2D).
    #[inline]
    pub fn transverse_at(&self, s: usize) -> u32 {
        self.transverse.get(s).copied().unwrap_or(0)
    }

    /// A reaction–diffusion field sampled at site `s`.
    #[inline]
    pub fn sample(&self, rd: &ReactionDiffusion, values: &[f64], s: usize) -> f64 {
        rd.sample(
            values,
            self.lateral[s],
            self.transverse_at(s),
            self.distal[s],
        )
    }
}

/// The parts a project switched on, and their shared state.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Model {
    morphogenesis: Option<MorphogenesisConfig>,
    world: World,
    terms: Vec<Term>,
    constraints: Vec<Constraint>,
    steps: Vec<Step>,
    /// Temperature per type (`None`: the run's), when `temperature_by_type` is set.
    motility: Option<[Option<f64>; CellType::MAX]>,
    /// Indices into the bond list of the surface's own neighbourhood (empty: all bonds).
    surface_select: Vec<u8>,
    /// The linked types, when the project has `links`.
    linked: Option<[bool; CellType::MAX]>,
    /// Indices into the bond list of the face neighbours (empty: all bonds), when the
    /// links follow CompuCell3D's `PlasticityTracker` (`links.update: compucell3d`).
    link_faces: Option<Vec<u8>>,
    /// Face indices, receivers and senders of the stop-signal contacts.
    stop_contacts: Option<(Vec<u8>, [bool; CellType::MAX], [bool; CellType::MAX])>,
    /// Bond indices, receivers and senders of the desensitizing contacts.
    sensing_contacts: Option<(Vec<u8>, [bool; CellType::MAX], [bool; CellType::MAX])>,
    /// Types whose centres the immune-cell parts need (`None` when no part needs them).
    centre_types: Option<[bool; CellType::MAX]>,
    /// Max_Act per type, when the project has `act`.
    act_max: Option<[u16; CellType::MAX]>,
}

impl Model {
    /// The model of a configuration, or `None` if it enables no extension.
    pub fn new(sim: &SimulationConfig, cells: &Cells) -> Option<Self> {
        if sim.morphogenesis.is_none() && sim.surface_constraint.is_none() && !sim.has_biology() {
            return None;
        }
        let morph = sim.morphogenesis.clone();
        let side = morph
            .as_ref()
            .map_or(Default::default(), |m| m.proximal_side);
        let axis = Axis::new(side, sim.width, sim.height, sim.depth);
        let mut world = World {
            axis,
            boundary: sim.boundary_condition,
            hex: sim.geometry().is_hex(),
            target_areas: sim.target_areas(),
            lateral: Vec::new(),
            distal: Vec::new(),
            transverse: Vec::new(),
            domain_length: axis.distal_len() as f64,
            limit: axis.distal_len(),
            triggered_length: 0.0,
            division_pause_until: 0,
            rd: None,
            sam: Vec::new(),
            growth: vec![0.0; cells.len()],
            steps: 0,
            divisions: 0,
            differentiations: 0,
            gradients: Vec::new(),
            volume_target: Vec::new(),
            surface_target: Vec::new(),
            deaths: 0,
            apoptoses: 0,
            fields: Vec::new(),
            transitions: 0,
            surface_base: [0.0; CellType::MAX],
            surface_from_volume: [0.0; CellType::MAX],
            surface_factor: 1.0,
            links: Vec::new(),
            ruptured_links: 0,
            polarity: None,
            dendrites: None,
            sensitivity: None,
            turnover: None,
            pending_activity: Vec::new(),
            division_volume: Vec::new(),
        };
        let types = sim.types();
        let (mut terms, mut constraints, mut steps) = (Vec::new(), Vec::new(), Vec::new());
        if let Some(config) = &morph {
            let n = sim.geometry().len();
            world.lateral.reserve(n);
            world.distal.reserve(n);
            if sim.is_3d() {
                world.transverse.reserve(n);
                for z in 0..sim.depth {
                    for y in 0..sim.height {
                        for x in 0..sim.width {
                            let (l, t, d) = axis.split3(x, y, z);
                            world.lateral.push(l);
                            world.transverse.push(t);
                            world.distal.push(d);
                        }
                    }
                }
            } else {
                for y in 0..sim.height {
                    for x in 0..sim.width {
                        let (l, d) = axis.split(x, y);
                        world.lateral.push(l);
                        world.distal.push(d);
                    }
                }
            }
            world.domain_length = config
                .domain
                .as_ref()
                .map_or(axis.distal_len() as f64, |d| d.initial_length as f64);
            world.limit = world.domain_length.floor() as u32;
            world.rd = config.reaction_diffusion.as_ref().map(|c| {
                ReactionDiffusion::new(
                    c,
                    axis.lateral_len(),
                    axis.transverse_len(),
                    axis.distal_len(),
                )
            });
            if config.sam.is_some() {
                world.sam = vec![0.0; n];
            }
            let mu = config.haptotaxis.by_type(&types);
            if mu.iter().any(|&m| m != 0.0) {
                terms.push(Term::Haptotaxis { mu });
            }
            if let Some(domain) = &config.domain {
                constraints.push(Constraint::Domain);
                steps.push(Step::DomainGrowth(domain.clone()));
            }
            if config.reaction_diffusion.is_some() {
                steps.push(Step::ReactionDiffusion);
            }
            if let Some(sam) = &config.sam {
                steps.push(Step::Secretion {
                    rate: sam.secretion.by_type(&types),
                    decay: sam.decay,
                });
            }
            world.gradients = config.gradients.clone();
            let ty = |name: &str| types.id(name).expect("validated type");
            let mut rows = Vec::new();
            if let Some(rule) = &config.differentiation {
                rows.push(Transition {
                    from: ty(&rule.from),
                    to: ty(&rule.to),
                    when: vec![Condition {
                        field: FieldRef::Activator,
                        above: true,
                        threshold: rule.threshold,
                    }],
                });
            }
            for row in &config.type_transitions {
                let when = row
                    .when
                    .iter()
                    .map(|c| Condition {
                        field: match c.field.as_str() {
                            "activator" => FieldRef::Activator,
                            "inhibitor" => FieldRef::Inhibitor,
                            "sam" => FieldRef::Sam,
                            name => FieldRef::Gradient(
                                config
                                    .gradients
                                    .iter()
                                    .position(|g| g.name == name)
                                    .expect("validated field"),
                            ),
                        },
                        above: c.above.is_some(),
                        threshold: c.above.or(c.below).expect("validated threshold"),
                    })
                    .collect();
                rows.push(Transition {
                    from: ty(&row.from),
                    to: ty(&row.to),
                    when,
                });
            }
            if !rows.is_empty() {
                steps.push(Step::TypeTransitions(rows));
            }
            if let Some(growth) = &config.growth {
                steps.push(Step::GrowthAndDivision {
                    doubling: growth.doubling_mcs.by_type(&types),
                    target_density: growth.target_density,
                    division: growth.division,
                });
            }
        }
        // A surface is counted in bonds inside the engine, but a configured target or
        // threshold is in units of surface: on a hexagonal lattice a bond is worth
        // `surface_factor()` of those, so a target divided by it, and a λ multiplied by
        // its square, give the same energy without touching the hot loop.
        let smf = sim.geometry().surface_factor();
        let scale_target = |t: [f64; CellType::MAX]| t.map(|v| v / smf);
        let mut surface_base = [0.0; CellType::MAX];
        let mut surface_select = Vec::new();
        if let Some(surface) = &sim.surface_constraint {
            if surface.is_flexible() {
                surface_base = scale_target(surface.target.by_type(&types));
                let by_type = crate::biology::listed(&surface.lambda_by_type, &types);
                let lambda =
                    std::array::from_fn(|t| by_type[t].unwrap_or(surface.lambda) * smf * smf);
                if let Some(order) = surface.neighbor_order
                    && order != sim.bond_order()
                {
                    let g = sim.geometry();
                    surface_select = crate::neighborhood::select(
                        crate::neighborhood::offset_set(&g, sim.bond_order()).first(),
                        crate::neighborhood::offset_set(&g, order).first(),
                    );
                }
                terms.push(Term::SurfaceFlex { lambda });
            } else {
                terms.push(Term::Surface {
                    lambda: surface.lambda * smf * smf,
                    target: scale_target(surface.target.by_type(&types)),
                });
            }
        }
        if let Some(volume) = &sim.volume_constraint {
            terms.push(Term::Volume {
                lambda: volume.lambda.by_type(&types),
            });
        }
        if !sim.fields.is_empty() {
            world.fields = sim
                .fields
                .iter()
                .map(|f| fields::Field::new(f, sim, &types))
                .collect();
            steps.insert(0, Step::Fields);
        }
        world.surface_factor = smf;
        world.surface_base = surface_base;
        if let Some(surface) = &sim.surface_constraint {
            world.surface_from_volume = scale_target(surface.from_volume.by_type(&types));
        }
        let ty = |name: &str| types.id(name).expect("validated type");
        let mask = |names: &[String]| {
            let mut m = [false; CellType::MAX];
            for name in names {
                m[crate::biology::type_index(&types, name).expect("validated type")] = true;
            }
            m
        };
        let field = |name: &str| {
            sim.fields
                .iter()
                .position(|f| f.name == name)
                .expect("validated field")
        };
        let level = |l: &crate::biology::FieldLevel| steppables::Level {
            fields: std::iter::once(&l.field)
                .chain(&l.plus)
                .map(|name| field(name))
                .collect(),
            above: l.above,
            below: l.below,
        };
        let levels = |ls: &[crate::biology::FieldLevel]| ls.iter().map(&level).collect();
        // A shared-surface threshold is in face bonds, not in the units a surface target
        // is in: CompuCell3D's `NeighborTracker` counts `commonSurfaceArea` as a plain
        // integer, where its `SurfaceTracker` scales a cell's own surface by `surfaceMF`.
        // So these are not converted, and `free` (the surface that touches none of the
        // listed types) mixes the two the way the published steppable does:
        // `cell.surface - totalArea`.
        let contact = |c: &crate::biology::ContactCondition| steppables::Contact {
            with: mask(&c.with),
            above: c.above,
            below: c.below,
            free: c.free,
        };
        let contacts = |cs: &[crate::biology::ContactCondition]| cs.iter().map(&contact).collect();
        if let Some(b) = &sim.cell_behaviour
            && (!b.growth.is_empty()
                || !b.transitions.is_empty()
                || !b.random_changes.is_empty()
                || !b.secretion.is_empty())
        {
            steps.push(Step::Behaviour(Box::new(steppables::Behaviour {
                growth: b
                    .growth
                    .iter()
                    .map(|g| {
                        // The older `contact` limit is one more contact condition.
                        let mut list: Vec<steppables::Contact> = contacts(&g.contacts);
                        if let Some(c) = &g.contact {
                            list.push(steppables::Contact {
                                with: mask(&c.with),
                                above: None,
                                below: Some(c.below),
                                free: false,
                            });
                        }
                        steppables::Growth {
                            types: mask(&g.types),
                            field: (!g.field.is_empty()).then(|| field(&g.field)),
                            volume_rate: g.volume_rate,
                            surface_rate: g.surface_rate,
                            k: g.k,
                            above: g.above,
                            after_mcs: g.after_mcs,
                            conditions: levels(&g.conditions),
                            contacts: list,
                            jitter: g.jitter,
                        }
                    })
                    .collect(),
                transitions: b
                    .transitions
                    .iter()
                    .map(|r| steppables::FieldRule {
                        from: mask(&r.from),
                        to: ty(&r.to),
                        field: (!r.field.is_empty()).then(|| field(&r.field)),
                        above: r.above.is_some(),
                        threshold: r.above.or(r.below).unwrap_or(0.0),
                        after_mcs: r.after_mcs,
                        conditions: levels(&r.conditions),
                        contacts: contacts(&r.contacts),
                        kills: sim.is_dying(&r.to),
                    })
                    .collect(),
                random: b
                    .random_changes
                    .iter()
                    .map(|r| steppables::RandomRule {
                        from: mask(&r.from),
                        to: ty(&r.to),
                        probability: r.probability,
                        conditions: levels(&r.conditions),
                        contacts: contacts(&r.contacts),
                        kills: sim.is_dying(&r.to),
                    })
                    .collect(),
                secretion: b
                    .secretion
                    .iter()
                    .map(|r| steppables::BoundarySecretion {
                        types: mask(&r.types),
                        field: field(&r.field),
                        rate: r.rate,
                        conditions: levels(&r.conditions),
                        contacts: contacts(&r.contacts),
                    })
                    .collect(),
                fields: sim.fields.len(),
                interval: b.interval_mcs,
            })));
        }
        if !sim.apoptosis.is_empty() {
            steps.push(Step::Apoptosis(
                sim.apoptosis
                    .iter()
                    .map(|r| RandomTransition {
                        from: ty(&r.from),
                        to: ty(&r.to),
                        probability: r.probability,
                        kills: sim.is_dying(&r.to),
                    })
                    .collect(),
            ));
        }
        if !sim.death.is_empty() {
            let rules = crate::biology::listed(&sim.death, &types);
            steps.push(Step::Death(Box::new(steppables::Death {
                shrink: std::array::from_fn(|t| rules[t].map_or(0.0, |r| r.shrink_per_mcs)),
                floor: std::array::from_fn(|t| rules[t].and_then(|r| r.floor)),
                dying: std::array::from_fn(|t| rules[t].is_some()),
                interval: std::array::from_fn(|t| rules[t].map_or(1, |r| r.interval_mcs.max(1))),
            })));
        }
        if let Some(b) = &sim.cell_behaviour
            && !b.division.is_empty()
        {
            let mut rule: [Option<steppables::DivideRule>; CellType::MAX] =
                std::array::from_fn(|_| None);
            for r in &b.division {
                for name in &r.types {
                    rule[ty(name).index()] = Some(steppables::DivideRule {
                        above_volume: r.above_volume,
                        daughter: ty(&r.daughter),
                        alternative: r
                            .daughter_instead
                            .as_ref()
                            .map(|a| (ty(&a.to), a.probability, levels(&a.conditions))),
                        halve: r.halve_targets,
                    });
                }
            }
            steps.push(Step::Division(Box::new(steppables::Divide {
                rule,
                method: b.division_method,
                interval: b.interval_mcs,
            })));
        }
        let mut link_faces = None;
        if let Some(links) = &sim.links {
            let tracked = links.update == crate::biology::LinkUpdate::Compucell3d;
            terms.push(Term::Links {
                lambda: links.lambda,
                target: links.target_length,
                max: links.max_length,
                tracked,
            });
            if tracked {
                link_faces = Some(crate::neighborhood::face_indices(
                    &sim.geometry(),
                    sim.bond_order(),
                ));
            } else {
                steps.push(Step::Ruptures {
                    max: links.max_length,
                });
            }
        }
        if !sim.chemotaxis.is_empty() {
            terms.push(Term::Chemotaxis(
                sim.chemotaxis
                    .iter()
                    .map(|r| terms::Chemotaxis {
                        field: field(&r.field),
                        cell_type: ty(&r.cell_type),
                        lambda: r.lambda,
                        saturation: r.saturation,
                        towards: if r.towards.is_empty() {
                            [true; CellType::MAX]
                        } else {
                            mask(&r.towards)
                        },
                        extension_only: r.extension_only,
                        sensitive_only: r.sensitive_only,
                    })
                    .collect(),
            ));
        }
        let grid = motility::Grid::new([sim.width, sim.height, sim.depth], sim.boundary_condition);
        let faces = || crate::neighborhood::face_indices(&sim.geometry(), sim.bond_order());
        let mut stop_contacts = None;
        let mut centre_types: Option<[bool; CellType::MAX]> = None;
        let mut add_centres = |m: &[bool; CellType::MAX]| {
            let c = centre_types.get_or_insert([false; CellType::MAX]);
            for t in 0..CellType::MAX {
                c[t] |= m[t];
            }
        };
        if !sim.frozen.is_empty() {
            constraints.push(Constraint::Frozen(mask(&sim.frozen)));
        }
        if let Some(p) = &sim.persistence {
            let persistent = mask(&p.types);
            add_centres(&persistent);
            let receivers = p
                .stop
                .as_ref()
                .map_or([false; CellType::MAX], |s| mask(&s.types));
            if let Some(stop) = &p.stop {
                stop_contacts = Some((faces(), receivers, mask(&stop.by)));
            }
            world.polarity = Some(motility::Polarity {
                grid,
                persistent,
                max: p.max_propensity,
                decay: p.decay,
                interval: p.interval_mcs as u64,
                retraction: p.retraction,
                receivers,
                at_updates: p.stop.as_ref().is_some_and(|s| s.at_updates),
                passive: p.stop.as_ref().is_some_and(|s| s.passive),
                min_displacement: p.min_displacement,
                random_restart: p.on_stop != crate::motility::OnStop::Keep,
                turn_on_stop: p.on_stop == crate::motility::OnStop::Turn,
                restart: p.restart,
                whole_sites: p.whole_site_centres,
                direction: Vec::new(),
                mu: Vec::new(),
                propensity: Vec::new(),
                stopped: Vec::new(),
                reference: Vec::new(),
            });
            terms.push(Term::Persistence);
            steps.push(Step::Persistence);
        }
        if let Some(d) = &sim.dendrites {
            let dendritic = mask(&d.types);
            let anchored = d.anchor == crate::motility::DendriteAnchor::Initial;
            if !anchored {
                add_centres(&dendritic);
            }
            world.dendrites = Some(motility::Dendrites {
                grid,
                dendritic,
                bundles: d.bundles,
                energy: d.extension_energy,
                max_growth: d.max_growth_mcs,
                max_failures: d.max_failures,
                retraction: d.retraction_probability,
                stops: mask(&d.stop_types),
                anchored,
                half_width: d.start_half_width,
                contact: d.contact.as_ref().map(|c| {
                    let sensing = if c.types.is_empty() {
                        dendritic
                    } else {
                        mask(&c.types)
                    };
                    (
                        mask(&c.with),
                        sensing,
                        c.retraction_probability,
                        (!c.face).then_some(c.reach),
                    )
                }),
                protect_face: d.protection == crate::motility::DendriteProtection::Face,
                cells: Vec::new(),
                anchors: Vec::new(),
                state: Vec::new(),
                count: vec![0; sim.geometry().len()],
                near: vec![0; sim.geometry().len()],
            });
            constraints.push(Constraint::Dendrites);
            terms.push(Term::Dendrites);
            steps.push(Step::Dendrites);
        }
        let mut sensing_contacts = None;
        if let Some(d) = &sim.desensitization {
            let types_mask = mask(&d.types);
            let gradient = match d.mechanism {
                crate::motility::DesensitizationMechanism::Contact => {
                    let bonds = match d.bonds {
                        crate::motility::ContactBonds::Face => faces(),
                        crate::motility::ContactBonds::All => Vec::new(),
                    };
                    sensing_contacts = Some((bonds, types_mask, mask(&d.by)));
                    None
                }
                crate::motility::DesensitizationMechanism::Gradient => {
                    add_centres(&types_mask);
                    Some((field(&d.field), d.threshold))
                }
            };
            world.sensitivity = Some(turnover::Sensitivity {
                types: types_mask,
                gradient,
                recovery: d.recovery_mcs as u64,
                desensitization: d.desensitization_mcs as u64,
                state: Vec::new(),
                until: Vec::new(),
            });
            steps.push(Step::Sensitivity);
        }
        if let Some(t) = &sim.turnover {
            let a = t.exit.axis.index();
            let dims = [sim.width, sim.height, sim.depth];
            world.turnover = Some(turnover::Turnover {
                grid,
                types: mask(&t.types),
                exit_axis: a,
                exit_layer: if t.exit.high { dims[a] - 1 } else { 0 },
                min: t.entry.min,
                max: t.entry.max,
                size: t.entry.size,
                into: mask(&t.entry.into),
                attempts: t.entry.attempts,
                three_d: sim.is_3d(),
                leaving: Vec::new(),
                pending: Vec::new(),
                entered: 0,
                exited: 0,
            });
            steps.push(Step::Turnover);
        }
        let mut act_max = None;
        if !sim.act.is_empty() {
            let mut max = [0u16; CellType::MAX];
            let mut scale = [0.0; CellType::MAX];
            for rule in &sim.act {
                let t = ty(&rule.cell_type).index();
                max[t] = rule.max as u16;
                scale[t] = rule.lambda / rule.max as f64;
            }
            act_max = Some(max);
            terms.push(Term::Act(act::Act { scale }));
            steps.push(Step::ActDecay);
        }
        if let Some(p) = &sim.proliferation {
            steps.push(Step::Proliferation(Box::new(p.resolve(&types))));
        }
        if !sim.connectivity.is_empty() {
            let g = sim.geometry();
            let bonds = crate::neighborhood::offset_set(&g, sim.bond_order());
            let mut c = act::Connectivity::new(mask(&sim.connectivity), g, bonds.first());
            c.strict = sim.connectivity_strict;
            c.exact = sim.connectivity_exact;
            c.faces = sim.connectivity_faces;
            if sim.connectivity_penalty > 0.0 {
                terms.push(Term::Connectivity(c, sim.connectivity_penalty));
            } else {
                constraints.push(Constraint::Connectivity(c));
            }
        }
        let linked = sim.links.as_ref().map(|l| mask(&l.types));
        if linked.is_some() && link_faces.is_none() {
            world.links = vec![Vec::new(); cells.len()];
        }
        let motility = (!sim.temperature_by_type.is_empty())
            .then(|| crate::biology::listed(&sim.temperature_by_type, &types));
        let mut model = Self {
            morphogenesis: morph,
            world,
            terms,
            constraints,
            steps,
            motility,
            surface_select,
            linked,
            link_faces,
            stop_contacts,
            sensing_contacts,
            centre_types,
            act_max,
        };
        model.reset_targets(cells);
        Some(model)
    }

    /// Sets every cell's real targets from its type (and its integer target area).
    fn reset_targets(&mut self, cells: &Cells) {
        let w = &mut self.world;
        if self.terms.iter().any(|t| matches!(t, Term::Volume { .. })) {
            w.volume_target = (0..cells.len() as u32)
                .map(|i| cells.target_area(CellId::new(i)) as f64)
                .collect();
        }
        if self
            .terms
            .iter()
            .any(|t| matches!(t, Term::SurfaceFlex { .. }))
        {
            w.surface_target = cells
                .types()
                .iter()
                .map(|t| w.surface_base[t.index()])
                .collect();
        }
    }

    /// The shared state, for tests.
    #[cfg(test)]
    pub fn world(&self) -> &World {
        &self.world
    }

    /// Writes the evolving part of the model (counters, per-cell targets, fields, links).
    pub(crate) fn write_checkpoint(&self, trackers: &Trackers, w: &mut crate::checkpoint::Writer) {
        let x = &self.world;
        for c in [
            x.steps,
            x.divisions,
            x.differentiations,
            x.deaths,
            x.apoptoses,
            x.transitions,
            x.ruptured_links,
        ] {
            w.u64(c);
        }
        w.f64s(&x.growth);
        w.f64s(&x.volume_target);
        w.f64s(&x.surface_target);
        w.u64(x.fields.len() as u64);
        for f in &x.fields {
            w.f64s(&f.values);
        }
        let links = self.links(trackers);
        w.u64(links.len() as u64);
        for list in links {
            w.u64(list.len() as u64);
            for &b in list {
                w.u32(b);
            }
        }
        if let Some(p) = &x.polarity {
            p.write(w);
        }
        if let Some(d) = &x.dendrites {
            d.write(w);
        }
        if let Some(s) = &x.sensitivity {
            s.write(w);
        }
        if let Some(t) = &x.turnover {
            t.write(w);
        }
        if self.proliferation().is_some() {
            w.f64s(&x.division_volume);
        }
        if let Some(a) = &trackers.activity {
            w.u64(a.activity.len() as u64);
            for &v in &a.activity {
                w.u32(v as u32);
            }
        }
    }

    /// Reads what [`Model::write_checkpoint`] wrote.
    pub(crate) fn read_checkpoint(
        &mut self,
        r: &mut crate::checkpoint::Reader<'_>,
    ) -> crate::error::Result<()> {
        let bad =
            || crate::error::SimulationError::invalid("checkpoint", "does not fit the project");
        let x = &mut self.world;
        for c in [
            &mut x.steps,
            &mut x.divisions,
            &mut x.differentiations,
            &mut x.deaths,
            &mut x.apoptoses,
            &mut x.transitions,
            &mut x.ruptured_links,
        ] {
            *c = r.u64()?;
        }
        let limit = u32::MAX as usize;
        x.growth = r.f64s(limit)?;
        x.volume_target = r.f64s(limit)?;
        x.surface_target = r.f64s(limit)?;
        if r.len(limit)? != x.fields.len() {
            return Err(bad());
        }
        for f in &mut x.fields {
            let values = r.f64s(limit)?;
            if values.len() != f.values.len() {
                return Err(bad());
            }
            f.values = values;
        }
        let n = r.len(limit)?;
        x.links = (0..n)
            .map(|_| {
                let k = r.len(limit)?;
                (0..k).map(|_| r.u32()).collect()
            })
            .collect::<crate::error::Result<_>>()?;
        if let Some(p) = &mut x.polarity {
            p.read(r)?;
        }
        if let Some(d) = &mut x.dendrites {
            let sites = d.count.len();
            d.read(r, sites)?;
        }
        if let Some(s) = &mut x.sensitivity {
            s.read(r)?;
        }
        if let Some(t) = &mut x.turnover {
            t.read(r)?;
        }
        if self.proliferation().is_some() {
            self.world.division_volume = r.f64s(limit)?;
        }
        let x = &mut self.world;
        if self.act_max.is_some() {
            let n = r.len(limit)?;
            x.pending_activity = (0..n)
                .map(|_| r.u32().map(|v| v.min(u16::MAX as u32) as u16))
                .collect::<crate::error::Result<_>>()?;
        }
        Ok(())
    }

    /// The energy terms, for tests.
    #[cfg(test)]
    pub fn terms(&self) -> &[Term] {
        &self.terms
    }

    /// The shared state, for tests that set it directly.
    #[cfg(test)]
    pub fn world_mut(&mut self) -> &mut World {
        &mut self.world
    }

    /// The watchers the parts need, built from the current state.
    pub fn trackers(&self, state: &State) -> Trackers {
        let mut trackers = Trackers::default();
        if self
            .terms
            .iter()
            .any(|t| matches!(t, Term::Surface { .. } | Term::SurfaceFlex { .. }))
        {
            trackers.surface = Some(SurfaceTracker::selecting(self.surface_select.clone()));
        }
        if let (Some(faces), Some(linked)) = (&self.link_faces, &self.linked) {
            trackers.links = Some(LinkTracker::new(
                faces.clone(),
                *linked,
                self.world.links.clone(),
            ));
        }
        let l = &state.lattice;
        let dims = [l.width(), l.height(), l.depth()];
        let b = self.world.boundary;
        let periodic =
            [0, 1, 2].map(|a| b.axis(a) == crate::neighborhood::BoundaryCondition::Periodic);
        if self.linked.is_some() || self.steps.iter().any(|s| matches!(s, Step::Behaviour(_))) {
            trackers.centre = Some(CentreTracker::new(dims, periodic));
        } else if let Some(only) = self.centre_types {
            trackers.centre = Some(CentreTracker::of_types(dims, periodic, only));
        }
        if let Some((faces, receivers, senders)) = &self.stop_contacts {
            trackers.contacts = Some(ContactTracker::new(faces.clone(), *receivers, *senders));
        }
        if let Some((bonds, receivers, senders)) = &self.sensing_contacts {
            trackers.sensing = Some(ContactTracker::new(bonds.clone(), *receivers, *senders));
        }
        if let Some(max) = self.act_max {
            let mut a = act::ActivityTracker::new(max);
            if self.world.pending_activity.len() == state.lattice.len() {
                a.activity = self.world.pending_activity.clone();
            }
            trackers.activity = Some(a);
        }
        trackers.rebuild(&state.lattice, &state.cells, &state.neighbors);
        trackers
    }

    /// Builds the watchers the parts need into `state`. Links that follow CompuCell3D
    /// move from the world (a checkpoint's) into their watcher, which keeps them.
    pub fn install_trackers(&mut self, state: &mut State) {
        state.trackers = self.trackers(state);
        self.world.pending_activity = Vec::new();
        if self.link_faces.is_some() {
            self.world.links = Vec::new();
        }
    }

    /// Every cell's linked cells: the watcher's when it keeps them, else the world's.
    fn links<'a>(&'a self, trackers: &'a Trackers) -> &'a [Vec<u32>] {
        trackers
            .links
            .as_ref()
            .map_or(&self.world.links, |t| &t.links)
    }

    /// Called at t = 0, once cell types and target areas are final: sets the per-cell
    /// targets, links neighbouring cells and perturbs the reaction–diffusion steady state.
    pub fn begin(&mut self, state: &mut State, rng: &mut SimRng) {
        self.reset_targets(&state.cells);
        if let Some(p) = self.proliferation() {
            let p = p.clone();
            let cells = &state.cells;
            if p.targets_from_volume {
                for (k, v) in self.world.volume_target.iter_mut().enumerate().skip(1) {
                    let id = CellId::new(k as u32);
                    if p.types[cells.cell_type(id).index()] {
                        *v = cells.area(id) as f64;
                    }
                }
            }
            // With `continue_cycles`, a cell draws among the volumes above its own, so
            // a run continues the cell cycles of the aggregate it starts from.
            self.world.division_volume = (0..cells.len())
                .map(|k| match k {
                    _ if k == 0 || !p.continue_cycles => steppables::draw_division_volume(&p, rng),
                    _ => {
                        let area = cells.area(CellId::new(k as u32)) as f64;
                        steppables::draw_division_volume_above(&p, area, rng)
                    }
                })
                .collect();
        }
        if let Some(linked) = &self.linked {
            let links = form_links(state, self.world.boundary, self.world.hex, linked);
            match &mut state.trackers.links {
                Some(t) => t.links = links,
                None => self.world.links = links,
            }
            self.world.ruptured_links = 0;
        }
        if let Some(rd) = &mut self.world.rd {
            rd.perturb(rng);
        }
        if let Some(p) = &mut self.world.polarity {
            p.begin(state, rng);
        }
        if let Some(d) = &mut self.world.dendrites {
            d.begin(state);
        }
    }

    /// The proliferation step, if the project has one.
    fn proliferation(&self) -> Option<&crate::kinetics::Proliferation> {
        self.steps.iter().find_map(|s| match s {
            Step::Proliferation(p) => Some(&**p),
            _ => None,
        })
    }

    /// The coupling seen by the Monte Carlo attempt.
    #[inline]
    pub fn coupling(&self) -> ModelCoupling<'_> {
        ModelCoupling { model: self }
    }

    /// One step: the counter, then every steppable in order.
    pub fn step(&mut self, state: &mut State, rng: &mut SimRng) {
        self.world.steps += 1;
        if let Some(centre) = &mut state.trackers.centre {
            if self.world.polarity.is_some() {
                // Motile cells among frozen obstacles fragment, and a fragment more than
                // half the lattice away has no defined centre: adding and later removing
                // it around references that moved in between would leave the sum off by
                // a period. Rebuilt from the lattice, every centre depends only on the
                // current state (and a resumed run sees the same centres).
                centre.rebuild_from(&state.lattice, &state.cells, &state.neighbors);
            } else {
                centre.recentre();
            }
        }
        let mut editor = CellEditor::new(state);
        for step in &self.steps {
            step.step(&mut self.world, &mut editor, rng);
        }
    }

    /// Each term's share of the full Hamiltonian, by name, in list order.
    pub fn energies(&self, state: &State) -> Vec<(&'static str, f64)> {
        self.terms
            .iter()
            .map(|t| (t.name(), t.total(&self.world, state)))
            .collect()
    }

    // ------------------------------------------------------------ observation

    /// Current domain length (sites), if the project has morphogenesis.
    pub fn domain_length(&self) -> Option<f64> {
        self.morphogenesis
            .as_ref()
            .map(|_| self.world.domain_length)
    }

    /// Names of the fields this configuration has, in a fixed order.
    pub fn field_names(&self) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        if self.world.rd.is_some() {
            names.extend(["activator".into(), "inhibitor".into()]);
        }
        if !self.world.sam.is_empty() {
            names.push("sam".into());
        }
        names.extend(self.world.gradients.iter().map(|g| g.name.clone()));
        names.extend(self.world.fields.iter().map(|f| f.name.clone()));
        names
    }

    /// A field sampled at every lattice site (row-major), or `None` if absent.
    /// A cell's real target volume (`None` without per-cell targets).
    pub fn target_volume(&self, id: CellId) -> Option<f64> {
        self.world.volume_target.get(id.index()).copied()
    }

    /// A cell's real target surface (`None` without per-cell targets).
    pub fn target_surface(&self, id: CellId) -> Option<f64> {
        self.world.surface_target.get(id.index()).copied()
    }

    pub fn field(&self, name: &str) -> Option<Vec<f64>> {
        if let Some(f) = self.world.fields.iter().find(|f| f.name == name) {
            return Some(f.values.clone());
        }
        self.field_at(name, 0..self.world.distal.len())
    }

    /// Replaces a diffusing field's values, site by site in row-major order. Returns
    /// `false` if no diffusing field has that name, or if `values` is the wrong length.
    pub fn set_field(&mut self, name: &str, values: &[f64]) -> bool {
        let Some(f) = self.world.fields.iter_mut().find(|f| f.name == name) else {
            return false;
        };
        if values.len() != f.values.len() {
            return false;
        }
        f.values.copy_from_slice(values);
        true
    }

    /// A field sampled at the given sites, in order.
    pub fn field_at(&self, name: &str, sites: impl Iterator<Item = usize>) -> Option<Vec<f64>> {
        let w = &self.world;
        match name {
            "activator" | "inhibitor" => {
                let rd = w.rd.as_ref()?;
                let values = if name == "activator" {
                    rd.activator()
                } else {
                    rd.inhibitor()
                };
                Some(sites.map(|s| w.sample(rd, values, s)).collect())
            }
            "sam" if !w.sam.is_empty() => Some(sites.map(|s| w.sam[s]).collect()),
            name if w.fields.iter().any(|f| f.name == name) => {
                let f = w.fields.iter().find(|f| f.name == name)?;
                Some(sites.map(|s| f.values[s]).collect())
            }
            name => {
                let g = w.gradients.iter().position(|g| g.name == name)?;
                Some(sites.map(|s| w.gradient_at(g, s)).collect())
            }
        }
    }

    /// Observables of the morphogenesis extension (`None` without it).
    pub fn measurements(&self, state: &State) -> Option<MorphogenesisMeasurements> {
        let config = self.morphogenesis.as_ref()?;
        let (lattice, cells) = (&state.lattice, &state.cells);
        let w = &self.world;
        let mut tissue_length = 0u32;
        for (s, id) in lattice.sites().iter().enumerate() {
            if !id.is_medium() {
                tissue_length = tissue_length.max(w.distal[s] + 1);
            }
        }
        let domain_sites = w.axis.section() as f64 * w.limit.min(w.axis.distal_len()) as f64;
        let occupied = lattice.len() as f64 - cells.area(CellId::MEDIUM) as f64;
        let (mut a_sum, mut a_min, mut a_max, mut a_n) = (0.0, f64::INFINITY, f64::NEG_INFINITY, 0);
        if let Some(rd) = &w.rd {
            let (nl, nd) = rd.rows();
            let scale = config
                .reaction_diffusion
                .as_ref()
                .map_or(1, |c| c.grid_scale);
            let rows = ((w.domain_length / scale as f64).ceil() as usize).min(nd);
            for &u in &rd.activator()[..rows * nl] {
                a_sum += u;
                a_min = a_min.min(u);
                a_max = a_max.max(u);
                a_n += 1;
            }
        }
        let finite = |x: f64| if x.is_finite() { x } else { 0.0 };
        let energy_haptotaxis = self
            .terms
            .iter()
            .find(|t| matches!(t, Term::Haptotaxis { .. }))
            .map_or(0.0, |t| t.total(w, state));
        Some(MorphogenesisMeasurements {
            mcs: w.steps as f64,
            domain_length: w.domain_length,
            tissue_length: tissue_length as f64,
            cell_density: if domain_sites > 0.0 {
                occupied / domain_sites
            } else {
                0.0
            },
            divisions: w.divisions,
            differentiations: w.differentiations,
            activator_mean: if a_n > 0 { a_sum / a_n as f64 } else { 0.0 },
            activator_min: finite(a_min),
            activator_max: finite(a_max),
            sam_total: w.sam.iter().sum(),
            sam_max: w.sam.iter().copied().fold(0.0, f64::max),
            energy_haptotaxis,
        })
    }

    /// Observables of the biology blocks (`None` without them).
    pub fn biology_measurements(
        &self,
        state: &State,
        types: &crate::cell::CellTypes,
        has_biology: bool,
    ) -> Option<crate::biology::BiologyMeasurements> {
        if !has_biology {
            return None;
        }
        let w = &self.world;
        let cells = &state.cells;
        let mut m = crate::biology::BiologyMeasurements::default();
        m.push("mcs", w.steps as f64);
        let mut count = [0u64; CellType::MAX];
        let mut volume = [0u64; CellType::MAX];
        let mut disappeared = 0u64;
        for id in cells.ids() {
            let a = cells.area(id);
            if a == 0 {
                disappeared += 1;
                continue;
            }
            let t = cells.cell_type(id).index();
            count[t] += 1;
            volume[t] += a as u64;
        }
        for t in types.biological() {
            m.push(format!("cells_{}", types.name(t)), count[t.index()] as f64);
        }
        for t in types.biological() {
            m.push(
                format!("volume_{}", types.name(t)),
                volume[t.index()] as f64,
            );
        }
        m.push("deaths", w.deaths as f64);
        m.push("apoptoses", w.apoptoses as f64);
        m.push("disappeared", disappeared as f64);
        if self
            .steps
            .iter()
            .any(|s| matches!(s, Step::Behaviour(_) | Step::Division(_)))
        {
            m.push("transitions", w.transitions as f64);
            m.push("divisions", w.divisions as f64);
        }
        if self.linked.is_some() {
            let links = self.links(&state.trackers);
            if let Some(max) = self.terms.iter().find_map(|t| match t {
                Term::Links {
                    max, tracked: true, ..
                } => Some(*max),
                _ => None,
            }) {
                // Lists need not be returned: count each linked pair once, and as
                // ruptured the pairs at least `max` apart (they exert no force).
                let centre = state.trackers.centre.as_ref().expect("centre watcher");
                let (mut pairs, mut long) = (0u64, 0u64);
                for (a, list) in links.iter().enumerate() {
                    for &b in list {
                        let back = links[b as usize].binary_search(&(a as u32)).is_ok();
                        if back && (b as usize) < a {
                            continue;
                        }
                        pairs += 1;
                        let ends = (
                            centre.centre(CellId::new(a as u32)),
                            centre.centre(CellId::new(b)),
                        );
                        if let (Some(p), Some(q)) = ends
                            && centre.distance(p, q) >= max
                        {
                            long += 1;
                        }
                    }
                }
                m.push("links", pairs as f64);
                m.push("ruptured_links", long as f64);
            } else {
                let n: usize = links.iter().map(Vec::len).sum();
                m.push("links", (n / 2) as f64);
                m.push("ruptured_links", w.ruptured_links as f64);
            }
        }
        if let Some(p) = &w.polarity {
            let (mut n, mut sum, mut stopped) = (0u64, 0.0, 0u64);
            for id in cells.ids() {
                if p.persistent[cells.cell_type(id).index()] && cells.area(id) > 0 {
                    let i = id.index();
                    n += 1;
                    sum += p.propensity.get(i).copied().unwrap_or(0.0);
                    stopped += p.stopped.get(i).copied().unwrap_or(false) as u64;
                }
            }
            m.push("propensity_mean", if n > 0 { sum / n as f64 } else { 0.0 });
            m.push("stopped_cells", stopped as f64);
        }
        if let Some(d) = &w.dendrites {
            let (sites, growing) = d.totals();
            m.push("bundle_sites", sites as f64);
            m.push("growing_bundles", growing as f64);
        }
        if let Some(s) = &w.sensitivity {
            let insensitive = cells
                .ids()
                .filter(|&id| cells.area(id) > 0 && !s.is_sensitive(id))
                .count();
            m.push("insensitive_cells", insensitive as f64);
        }
        if let Some(t) = &w.turnover {
            m.push("entered", t.entered as f64);
            m.push("exited", t.exited as f64);
            m.push("leaving", t.leaving.len() as f64);
        }
        for f in &w.fields {
            let (mut sum, mut min, mut max) = (0.0, f64::INFINITY, f64::NEG_INFINITY);
            let (mut medium_sum, mut medium_n) = (0.0, 0u64);
            for (v, id) in f.values.iter().zip(state.lattice.sites()) {
                sum += v;
                min = min.min(*v);
                max = max.max(*v);
                if id.is_medium() {
                    medium_sum += v;
                    medium_n += 1;
                }
            }
            let n = f.values.len().max(1) as f64;
            m.push(format!("{}_mean", f.name), sum / n);
            m.push(format!("{}_min", f.name), min);
            m.push(format!("{}_max", f.name), max);
            m.push(
                format!("{}_mean_medium", f.name),
                if medium_n > 0 {
                    medium_sum / medium_n as f64
                } else {
                    0.0
                },
            );
        }
        Some(m)
    }

    /// Whether each cell (by id) is sensitive to the `sensitive_only` chemotaxis rows
    /// (`None` without `desensitization`).
    pub fn sensitivity(&self, n: usize) -> Option<Vec<bool>> {
        let s = self.world.sensitivity.as_ref()?;
        Some(
            (0..n as u32)
                .map(|i| s.is_sensitive(CellId::new(i)))
                .collect(),
        )
    }

    /// Cells that entered and left so far (`None` without `turnover`).
    pub fn turnover_counts(&self) -> Option<(u64, u64)> {
        self.world.turnover.as_ref().map(|t| (t.entered, t.exited))
    }

    /// Checks the model's invariants.
    pub fn verify(
        &self,
        lattice: &Lattice,
        cells: &Cells,
        trackers: &Trackers,
    ) -> std::result::Result<(), String> {
        let w = &self.world;
        if w.growth.len() != cells.len() {
            return Err("growth bookkeeping out of step with the cell list".into());
        }
        if self.link_faces.is_some() {
            let links = self.links(trackers);
            if trackers.links.is_none() || links.len() != cells.len() {
                return Err("links out of step with the cell list".into());
            }
            for (a, list) in links.iter().enumerate() {
                if list.windows(2).any(|p| p[0] >= p[1])
                    || list
                        .iter()
                        .any(|&b| b as usize == a || b as usize >= cells.len())
                {
                    return Err(format!("links of cell {a} are not sorted"));
                }
            }
        } else if self.linked.is_some() {
            if w.links.len() != cells.len() {
                return Err("links out of step with the cell list".into());
            }
            for (a, list) in w.links.iter().enumerate() {
                if list.windows(2).any(|p| p[0] >= p[1])
                    || list
                        .iter()
                        .any(|&b| b as usize == a || !w.links[b as usize].contains(&(a as u32)))
                {
                    return Err(format!("links of cell {a} are not symmetric and sorted"));
                }
            }
        }
        for (name, targets) in [("volume", &w.volume_target), ("surface", &w.surface_target)] {
            if !targets.is_empty() && targets.len() != cells.len() {
                return Err(format!("{name} targets out of step with the cell list"));
            }
            if targets.iter().any(|x| !x.is_finite()) {
                return Err(format!("non-finite {name} target"));
            }
        }
        if self.constraints.contains(&Constraint::Domain)
            && let Some((s, _)) = lattice
                .sites()
                .iter()
                .enumerate()
                .find(|(s, id)| !id.is_medium() && w.distal[*s] >= w.limit)
        {
            return Err(format!("site {s} outside the domain is occupied by a cell"));
        }
        if let Some(p) = &w.polarity {
            p.verify()?;
        }
        if let Some(d) = &w.dendrites {
            d.verify(lattice)?;
        }
        if w.rd.as_ref().is_some_and(|rd| !rd.is_finite())
            || w.sam.iter().any(|x| !x.is_finite())
            || w.fields
                .iter()
                .any(|f| f.values.iter().any(|x| !x.is_finite()))
        {
            return Err("non-finite field value".into());
        }
        Ok(())
    }

    /// Feeds every field, the domain and the per-cell targets into a state digest. A
    /// model with none of them (only a surface constraint) adds nothing, so its digest is
    /// the plain one.
    pub fn hash_into(&self, trackers: &Trackers, write: &mut impl FnMut(&[u8])) {
        let w = &self.world;
        for x in w.volume_target.iter().chain(&w.surface_target) {
            write(&x.to_le_bytes());
        }
        for f in &w.fields {
            for x in &f.values {
                write(&x.to_le_bytes());
            }
        }
        for (a, list) in self.links(trackers).iter().enumerate() {
            for &b in list {
                write(&(a as u32).to_le_bytes());
                write(&b.to_le_bytes());
            }
        }
        if let Some(p) = &w.polarity {
            p.hash_into(write);
        }
        if let Some(d) = &w.dendrites {
            d.hash_into(write);
        }
        if let Some(s) = &w.sensitivity {
            s.hash_into(write);
        }
        if let Some(t) = &w.turnover {
            t.hash_into(write);
        }
        if let Some(a) = &trackers.activity {
            for v in &a.activity {
                write(&v.to_le_bytes());
            }
        }
        if self.morphogenesis.is_none() {
            return;
        }
        write(&w.domain_length.to_le_bytes());
        let triggered = self
            .morphogenesis
            .as_ref()
            .and_then(|m| m.domain.as_ref())
            .is_some_and(|d| d.density_trigger.is_some());
        if triggered {
            write(&w.division_pause_until.to_le_bytes());
        }
        if let Some(rd) = &w.rd {
            for x in rd.activator().iter().chain(rd.inhibitor()) {
                write(&x.to_le_bytes());
            }
        }
        for x in &w.sam {
            write(&x.to_le_bytes());
        }
    }
}

/// Links between every two cells of the linked types that share a face.
fn form_links(
    state: &State,
    boundary: Boundaries,
    hex: bool,
    linked: &[bool; CellType::MAX],
) -> Vec<Vec<u32>> {
    let (lattice, cells) = (&state.lattice, &state.cells);
    let mut links: Vec<std::collections::BTreeSet<u32>> = vec![Default::default(); cells.len()];
    let sites = lattice.sites();
    let is_linked = |id: CellId| !id.is_medium() && linked[cells.cell_type(id).index()];
    for (s, &id) in sites.iter().enumerate() {
        if !is_linked(id) {
            continue;
        }
        steppables::for_each_axial(boundary, hex, lattice, s, |n| {
            let other = sites[n];
            if other != id && is_linked(other) {
                links[id.index()].insert(other.get());
            }
        });
    }
    links.into_iter().map(|l| l.into_iter().collect()).collect()
}

/// The model as the Monte Carlo attempt sees it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ModelCoupling<'a> {
    model: &'a Model,
}

impl Coupling for ModelCoupling<'_> {
    const ACTIVE: bool = true;

    #[inline]
    fn allows(&self, state: &State, site: usize, old: CellId, new: CellId) -> bool {
        let world = &self.model.world;
        self.model
            .constraints
            .iter()
            .all(|c| c.allows(world, state, site, old, new))
    }

    #[inline]
    fn delta(
        &self,
        state: &State,
        site: usize,
        source: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64 {
        // −0.0 is the additive identity of IEEE arithmetic: with one term the sum is that
        // term's value, bit for bit.
        let mut sum = -0.0;
        for term in &self.model.terms {
            sum += term.delta(&self.model.world, state, site, source, around, old, new);
        }
        sum
    }

    #[inline]
    fn temperature(&self, state: &State, old: CellId, new: CellId, base: f64) -> f64 {
        let Some(motility) = &self.model.motility else {
            return base;
        };
        if base == 0.0 {
            // Annealing: the T = 0 rule for every cell.
            return 0.0;
        }
        let of = |id: CellId| motility[state.cells.cell_type(id).index()].unwrap_or(base);
        match (old.is_medium(), new.is_medium()) {
            (false, false) => of(old).min(of(new)),
            (true, false) => of(new),
            (false, true) => of(old),
            (true, true) => base,
        }
    }
}
