# Case studies

Each case study runs the example projects of one article and compares the results with
it, documenting the differences that remain rather than tuning them away.

## Graner & Glazier (1992)

[`projects/graner-glazier-1992.yaml`](../../projects/graner-glazier-1992.yaml) runs the
published model. The [case study](graner-glazier-1992/) reports the
results over seeds 42–46: the logarithmic sorting fits give R² ≥ 0.982 in all 15 fits,
against R² > 0.97 in the article, and the edge fractions match. Two quantitative
differences remain open, and the case study documents them rather than tuning them away.

## Glazier & Graner (1993)

J. A. Glazier & F. Graner, *Phys. Rev. E* 47, 2128 (1993) simulate 14 experiments with
the same model by changing the contact energies, T, λ or the initial condition. The
[case study](glazier-graner-1993/) lists them
([experiments.md](glazier-graner-1993/experiments.md)), runs all of
them from the projects in
[`projects/glazier-graner-1993/`](../../projects/glazier-graner-1993/), all from one shared
initial pattern as in the article, and compares the results
([reproduction.md](glazier-graner-1993/reproduction.md)). The
checkerboard, cell sorting (with its temperature and λ series), engulfment, position
reversal, partial sorting and dispersal reproduce the article. The exceptions: the
initial aggregate rounds more slowly, sorting at T = 80 loses cells too slowly, and the
cavity of Fig. 28 needs a vacancy-nucleation rate that the article does not give.

## Izaguirre et al. (2004)

[`projects/izaguirre-2004/izaguirre-2004-limb.yaml`](../../projects/izaguirre-2004/izaguirre-2004-limb.yaml)
applies the CompuCell model to the skeletal pattern of the avian limb, with the
published CPM, SAM, haptotaxis and reaction–diffusion parameters. The
[case study](izaguirre-2004/) runs seeds 1–4: as in the article, the
number of skeletal elements increases from the middle third (2) to the distal third
(3–4), set by γ. The single proximal element (humerus) does not form; linear stability
analysis shows that the published parameters do not select it, and the article's
differentiation threshold (0.75) lies below the steady state, so the case study uses
1.27. Both points are documented rather than tuned away.

## Cickovski et al. (2005), the 3D limb

[`projects/cickovski-2005/`](../../projects/cickovski-2005/) holds the 3D avian limb of the
CompuCell3D paper on the 71 × 36 × 211 lattice of its benchmark, a 2D counterpart, and
variants of both without the apical zone. The paper gives the mechanisms but few
numbers; the [case study](cickovski-2005/) lists what it gives, what
was chosen, and one inconsistency (its cell count does not fit its lattice). It tests
the paper's Fig. 7 claim with a measured connectivity observable. In 3D the
non-condensing zone stays connected with or without the apical zone (3 seeds each), as
the paper says. In 2D without the apical zone the condensations split the growing tip
(14 of 50 late samples over 5 seeds, against none with it); the zone as a whole stays
connected. The 4,250 MCS 3D run takes 216 s on one core; the paper reports 7 h on 2005
hardware.

## Shirinifard et al. (2009), a vascular tumour

[`projects/shirinifard-2009/`](../../projects/shirinifard-2009/) converts the CompuCell3D
model published with the paper (Code S1) value by value, with the CompuCell3D semantics
read in its source. The [case study](shirinifard-2009/) reproduces
stage A, the tumour without angiogenesis: exponential growth for 10 days, then a
plateau at about 900 live cells and 200 µm across, with a hypoxic core, necrosis and a
viable rim towards the vessels; the onsets come a day later than in the paper, and the
vessels do not rupture. The host tissue's oxygen uptake is set by the paper's rule
(20 mmHg on average), not Code S1's value. In stage B the paper's switch activates
neovascular cells hours after hypoxia, but Code S1's contact limits stop them from
growing: the vessel walls compact here to twice the shared surface of the initial
state, for reasons not found. With the limits scaled by that factor (a documented
sensitivity run), sprouts, a peri-tumour network and a cylindrical tumour follow as in
the paper up to day 25–30, after which the neovascular cells overgrow. A 75-day run
takes 12 h on one core; the paper reports 7 days.

## Beltman et al. (2007), T cells and dendritic cells

[`projects/beltman-2007/`](../../projects/beltman-2007/) models a 100 µm cube of lymph node
from the paper's description (its code was not published): 3530 T cells that move
persistently, 150 dendritic cells with dendrites, and 3000 frozen rods of reticular
network. The [case study](beltman-2007/) reproduces the T cells'
motility (9.4 µm/min against 10.1, turning angle 27° against 29°) and their brief
contacts with dendritic cells without antigen. It also reproduces the paper's main
result: neither a stop signal nor strong adhesion alone makes contacts with
antigen-bearing cells last, and the two together do. As in the paper's Fig. 4, shown
next to its traced curves, slow dendrite retraction lengthens the contacts, and a
longer observation window shortens the measured contacts. Four readings of open
details were found by tracing deviations to their cause: persistence on retractions
too, stop signals at the 20-s updates, stopped cells not pulled along by their
neighbours, and protection of only the face neighbours of a dendrite. Three deviations
remain open: stronger adhesion lengthens the first-hour contacts less than in the
paper, some contacts last a day or more (mean 131 min against 80 over 2.5 days), and
intercontact times are shorter (10 min against 38). A 2.5-day run takes 9 h on one core.

## Beltman et al. (2007), lymph node topology and T-cell migration

[`projects/beltman-2007-topology/`](../../projects/beltman-2007-topology/) models the
companion *J. Exp. Med.* paper with the same engine blocks. It has 3030 persistent T
cells, 145 DCs with a large target surface and 3000 frozen rods, and no dendrites or
antigen. The [case study](beltman-2007-topology/) reproduces a
random walk with a realistic motility coefficient at Δt = 15–20 s (55–65 µm²/min,
persistence time ~2 min). It also reproduces small, short-lived T-cell streams that
become global without the network, and contacts with DCs of the paper's duration
(1.45 min against 1.3). Scanning rates match the paper's Fig. 4B–C, and velocity
fluctuations show no periodicity in long series. Table I's J_DC,T is corrected from
its surface tension. Two deviations remain open: short update times slow the cells
less than in the paper, and global streams in sparse networks are weaker. The 24
runs take about 30 min on four cores. An investigation of the open deviations traces
the low motility at Δt = 20 s to the fitted stop rule and finds no reading of the rules
that reproduces the paper's jump between 10 and 15 s.

## Vroomans et al. (2012), chemotaxis of T cells towards dendritic cells

[`projects/vroomans-2012/`](../../projects/vroomans-2012/) adds a chemokine secreted by
dendritic cells to the T cell–DC model, with desensitization of T cells after a DC
contact and a flow of T cells through a 500 µm square of lymph node (2D), from the
paper's description. The [case study](vroomans-2012/) reproduces the paper's Fig. 3:
chemotaxis raises the number of different T cells each DC meets and shortens the
contacts; desensitization on contact triples the gain, more so with longer recovery
times; without it T cells crowd around the DCs. Contact durations match within 1–4 s,
unique contacts at the largest μc within 2–12 %. It also reproduces the linear
long-term scanning of Fig. 4B, the migration-angle signatures of Fig. 2, the motility
coefficients of Fig. 1, and, with a single producing DC, a nearly threefold rise in
the T cells that find it without a shorter search (Fig. S3). One factor is free: the
chemokine production is 50× the published value, which only rescales μc. The gain at
small μc is about 20 % below the paper's, and chemotaxis lowers the T-cell influx more.
The 3D runs of Fig. 5 (search times of 40–50 h) are not run. The run set takes about
5 h on four cores.

## Niculescu, Textor & de Boer (2015), shape-driven cell migration

[`projects/niculescu-2015/`](../../projects/niculescu-2015/) adds the Act model, a
per-site memory of recent extensions that turns membrane ruffles into protrusions, to a
single cell, a cell in a chemokine gradient, a dish of migrating cells and a T cell in
skin. The [case study](niculescu-2015/) reproduces the single-cell maps of Figs 4–5
(orientation, turning angle, length and speed within 1–3 % at all 16 parameter
points), the chemotaxis curves of Fig. 8 for plain, amoeboid and keratocyte-like cells,
the protrusion angles of Fig. 7, and the steep onset of collective migration of
keratocyte-like cells at neutral adhesion (Fig. 9). The authors' published code
confirms the Act rule and supplied the connectivity rule's exemption. In tissue
(Fig. 11) persistence and speeds below full coverage match, but full skin does not slow
the T cell as in the paper, and the scanned fractions depend on a lattice size the
paper does not give. The run set takes about 6 h on four cores. An investigation rules
out the speed measure, the lattice size and skin cells with activity as causes of the
missing slowdown.

## Belousov et al. (2024), Poissonian cellular Potts models

[`projects/belousov-2024/`](../../projects/belousov-2024/) models the sorting of epiblast
and primitive-endoderm cells in a mouse inner cell mass with the paper's Poissonian
kinetics: every voxel changes at an action rate of its type, time is physical (minutes),
and the temperature is the real 37 °C. The engine gained the `kinetics` block (action rates,
the softmax over neighbour values, an active exponent), the `proliferation` block (growth
and division at measured volumes) and the paper's connectivity test. The
[case study](belousov-2024/) reproduces the Ising check of Fig. 2, and the sorting score
and cell aspect ratios of Fig. 3 from 50 runs (RMS 0.024 from the paper's simulation over
8 h; aspect ratios within 0.03, without fitting). Faster PrE kinetics promote sorting
(Fig. 4a), and active fluctuations or a high effective temperature complete sorting without
growth, as in Fig. 4(c) (s(480) within 0.07 of the paper for φ̄ = −4 to −8·10⁴ k_BT and k_BT_e ≥ 10⁴ k_BT).
Two deviations remain open. Without growth the aggregate freezes at a score of 0.16
instead of 0.24, so slow growth needs about twice the paper's rate to sort as far. Of the
readings tested, only the preparation of the initial aggregate, which the paper does not
detail, moves this plateau much. And the action rates matter less than in the paper:
with growth, all 60 random rate combinations sort to 0.91–0.96 in 8 h. The run set takes about 5 h on four cores.


## Kleinstreuer et al. (2013), disruption of blood-vessel development

[`projects/kleinstreuer-2013/`](../../projects/kleinstreuer-2013/) grows an embryonic
capillary plexus from endothelial tip and stalk cells, macrophages and pericytes under
seven diffusing signals on a 300 × 300 hexagonal lattice, and disrupts it with the
thalidomide analog 5HPP-33 at two concentrations. The engine gained CompuCell3D's 2D
hexagonal lattice with its surface factor, bilinear field coupling, sources applied once
per MCS, secretion where two cell types touch, behaviour conditioned on the border a cell
shares with given types, and the uniform box initializer. The [case study](kleinstreuer-2013/)
scores 30 runs of each condition with AngioTool's measures and compares them with the
article's own table and with its Fig. 1 panels, digitised and scored the same way. The
control closes at the article's rate and settles at 54.9 % vessel area against its 51.9 %
in Fig. 1 (55.1 ± 1.3 against 57.5 ± 1.8 over 30 runs), each of the seven fields peaks
within 13 % of the published colour bars with nothing fitted, and at the high
concentration the plexus fails to form, 25.5 % vessel area against the article's 28.7 %,
breaking into hundreds of pieces. Three readings of the published CompuCell3D model
decide the result, and the case study tests each one against the article's own figures:
the secretion plugin fires once per MCS where the solver runs four times, `commonSurfaceArea`
is a bond count rather than scaled surface, and `CouplingTerm` is bilinear. What does not
match: the low concentration thickens the plexus in the article but not here, and our
skeletons carry about 1.5 times its junctions and end points at the same vessel area.
