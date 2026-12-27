import type { ReactNode } from 'react';

import { Switch } from '@/components/ui/switch';
import { ToggleGroup, ToggleGroupItem } from '@/components/ui/toggle-group';
import { formatDuration, formatInt, formatPercent, formatRate, formatTime } from '@/lib/format';
import { useRunService } from '@/hooks/use-run-service';
import { useViewService } from '@/hooks/use-view-service';
import { useSlice } from '@/state/app-state.context';
import type { VolumeView } from '@/models/lattice.model';
import { activeProject } from '@/state/library/library.selectors';
import { typeLabel } from '@/helpers/palette.helper';
import type { ColorMode } from '@/models/lattice.model';
import { boundaryPairs, measured } from '@/helpers/chart.helper';

/** Right-hand panel of the Tissue view: display options, progress and live statistics. */
export function RunPanel() {
  return (
    <aside aria-label="Run" className="flex w-72 shrink-0 flex-col overflow-y-auto border-l border-border bg-sidebar">
      <DisplaySection />
      <VolumeSection />
      <ProgressSection />
      <StatisticsSection />
      <BoundariesSection />
    </aside>
  );
}

function Section({ title, aside, children }: { title: string; aside?: ReactNode; children: ReactNode }) {
  return (
    <section className="flex flex-col gap-3 border-b border-border px-4 py-4">
      <div className="flex items-center justify-between">
        <h2 className="text-xs font-medium text-muted-foreground">{title}</h2>
        {aside}
      </div>
      {children}
    </section>
  );
}

function DisplaySection() {
  const viewService = useViewService();
  const { colorMode, outlines } = useSlice('view');
  const morphogenesis = activeProject(useSlice('library'))?.project.simulation.morphogenesis;
  const hasActivator = morphogenesis?.reaction_diffusion !== undefined;
  const hasSam = morphogenesis?.sam !== undefined;
  return (
    <Section title="Display">
      <ToggleGroup
        id="color-mode"
        aria-label="Colour cells by"
        value={[colorMode]}
        onValueChange={(value: string[]) => {
          const mode = value[0] as ColorMode | undefined;
          if (mode) {
            viewService.setColorMode(mode);
          }
        }}
      >
        <ToggleGroupItem value="type" id="color-type">
          Type
        </ToggleGroupItem>
        <ToggleGroupItem value="cell" id="color-cell">
          Cells
        </ToggleGroupItem>
        <ToggleGroupItem value="grayscale" id="color-grayscale">
          Print
        </ToggleGroupItem>
        {hasActivator && (
          <ToggleGroupItem value="activator" id="color-activator">
            Activator
          </ToggleGroupItem>
        )}
        {hasSam && (
          <ToggleGroupItem value="sam" id="color-sam">
            SAM
          </ToggleGroupItem>
        )}
      </ToggleGroup>
      <label className="flex items-center justify-between text-[13px]">
        Cell boundaries
        <Switch
          id="outlines"
          checked={outlines}
          onCheckedChange={(on) => {
            viewService.setOutlines(on);
          }}
        />
      </label>
    </Section>
  );
}

/** 3D lattices only: slices or the 3D view, slice positions, and the type filter. */
function VolumeSection() {
  const viewService = useViewService();
  const { depth, width, height, slice, view, typeNames, hiddenTypes } = useSlice('lattice');
  if (depth <= 1) {
    return null;
  }
  const sliders: { axis: 'x' | 'y' | 'z'; label: string; size: number }[] = [
    { axis: 'z', label: 'xy slice at z', size: depth },
    { axis: 'y', label: 'xz slice at y', size: height },
    { axis: 'x', label: 'yz slice at x', size: width },
  ];
  return (
    <Section title={`3D lattice · ${width} × ${height} × ${depth}`}>
      <ToggleGroup
        id="volume-view"
        aria-label="Show the lattice as"
        value={[view]}
        onValueChange={(value: string[]) => {
          const next = value[0] as VolumeView | undefined;
          if (next) {
            viewService.setVolumeView(next);
          }
        }}
      >
        <ToggleGroupItem value="slices" id="view-slices">
          Slices
        </ToggleGroupItem>
        <ToggleGroupItem value="volume" id="view-volume">
          3D
        </ToggleGroupItem>
      </ToggleGroup>
      {view === 'slices' &&
        sliders.map(({ axis, label, size }) => (
          <label key={axis} className="flex flex-col gap-1 text-[13px]">
            <span className="flex justify-between">
              {label}
              <span className="font-mono text-xs text-muted-foreground">
                {slice[axis]} / {size - 1}
              </span>
            </span>
            <input
              id={`slice-${axis}`}
              type="range"
              min={0}
              max={size - 1}
              step={1}
              value={slice[axis]}
              className="w-full accent-zinc-300"
              onChange={(e) => {
                viewService.setSlice({ ...slice, [axis]: Number(e.target.value) });
              }}
            />
          </label>
        ))}
      <fieldset className="flex flex-col gap-1.5">
        <legend className="mb-1 text-xs text-muted-foreground">Show cell types</legend>
        {typeNames.map((name, k) => {
          const code = k + 1;
          const shown = !hiddenTypes.includes(code);
          return (
            <label key={name} className="flex items-center justify-between text-[13px]">
              {typeLabel(name)}
              <Switch
                id={`show-type-${name}`}
                checked={shown}
                onCheckedChange={(on) => {
                  viewService.setHiddenTypes(on ? hiddenTypes.filter((t) => t !== code) : [...hiddenTypes, code]);
                }}
              />
            </label>
          );
        })}
      </fieldset>
      <p className="text-xs text-muted-foreground">
        The xy slice is the one recorded for replay and video. The 3D view shows the live state; drag to turn it.
      </p>
    </Section>
  );
}

function ProgressSection() {
  const { mcs } = useSlice('run');
  const live = useSlice('live');
  const duration = activeProject(useSlice('library'))?.project.protocol.simulation_mcs ?? 0;
  const fraction = duration > 0 ? Math.min(1, mcs / duration) : 0;
  return (
    <Section title="Progress" aside={<span className="font-mono text-xs">{formatPercent(fraction, 0)}</span>}>
      <div className="h-1.5 overflow-hidden rounded-full bg-muted" role="progressbar" aria-valuenow={Math.round(100 * fraction)} aria-valuemin={0} aria-valuemax={100}>
        <div className="h-full bg-foreground" style={{ width: `${(100 * fraction).toFixed(2)}%` }} />
      </div>
      <dl className="grid grid-cols-2 gap-y-1.5 text-[13px]">
        <Stat id="stat-time" label="Time">
          {formatTime(mcs)} MCS
        </Stat>
        <Stat id="stat-elapsed" label="Wall clock">
          {live.elapsedSeconds > 0 ? formatDuration(live.elapsedSeconds) : '—'}
        </Stat>
        <Stat id="stat-speed" label="Copy attempts">
          {live.attemptsPerSecond > 0 ? formatRate(live.attemptsPerSecond) : '—'}
        </Stat>
      </dl>
    </Section>
  );
}

function Stat({ id, label, children }: { id: string; label: string; children: ReactNode }) {
  return (
    <>
      <dt className="text-muted-foreground">{label}</dt>
      <dd id={id} className="text-right font-mono tabular-nums">
        {children}
      </dd>
    </>
  );
}

function orDash(value: number | null, format: (v: number) => string): string {
  return value === null ? '—' : format(value);
}

function StatisticsSection() {
  const runService = useRunService();
  const live = useSlice('live');
  const { annealedStatistics } = useSlice('playback');
  const { status, mcs } = useSlice('run');
  // One run measures one way; the choice opens again when the run starts over.
  const statisticsFixed = status === 'running' || mcs > 0;
  // Dark / light counts exist for the default types only; other projects show the total.
  const split = live.darkCells !== null || live.lightCells !== null;
  let cells = '—';
  if (live.activeCells !== null) {
    cells = split
      ? `${formatInt(live.activeCells)} (${orDash(live.darkCells, formatInt)} / ${orDash(live.lightCells, formatInt)})`
      : formatInt(live.activeCells);
  }
  return (
    <Section
      title="Statistics"
      aside={
        <label
          className="flex items-center gap-2 text-xs text-muted-foreground"
          title={
            statisticsFixed
              ? 'Fixed for this run: restart it to measure the other way'
              : 'Measure on a copy annealed at T = 0 (the published protocol)'
          }
        >
          Annealed
          <Switch
            id="annealed"
            checked={annealedStatistics}
            disabled={statisticsFixed}
            onCheckedChange={(on) => {
              runService.setPlayback({ annealedStatistics: on });
            }}
          />
        </label>
      }
    >
      <dl className="grid grid-cols-[1fr_auto] gap-y-1.5 text-[13px]">
        <Stat id="stat-cells" label={split || live.activeCells === null ? 'Cells (dark / light)' : 'Cells'}>
          {cells}
        </Stat>
        <Stat id="stat-energy" label="Energy H">
          {orDash(live.energy, formatInt)}
        </Stat>
        <Stat id="stat-area" label="Mean area">
          {orDash(live.meanArea, (v) => v.toFixed(1))}
        </Stat>
        <Stat id="stat-neighbors" label="Mean neighbours">
          {orDash(live.meanNeighbors, (v) => v.toFixed(2))}
        </Stat>
        <Stat id="stat-fragmented" label="Fragmented cells">
          {orDash(live.fragmentedCells, formatInt)}
        </Stat>
        <Stat id="stat-acceptance" label="Acceptance">
          {orDash(live.acceptance, (v) => formatPercent(v))}
        </Stat>
        <Stat id="stat-hash" label="State hash">
          <span title="Identical runs give identical hashes">{live.stateHash ? live.stateHash.slice(0, 10) : '—'}</span>
        </Stat>
      </dl>
    </Section>
  );
}

/** Boundary categories shown at most (projects with many types have many pairs). */
const MAX_BOUNDARIES = 6;

function BoundariesSection() {
  const { samples, annealed } = useSlice('measurements');
  const { typeNames } = useSlice('lattice');
  const last = samples.at(-1);
  // Heterotypic pairs first (the sorting signal); with many types, the largest ones.
  const pairs = boundaryPairs(typeNames);
  const ordered = [...pairs.filter((p) => p.kind === 'heterotypic'), ...pairs.filter((p) => p.kind !== 'heterotypic')];
  const shown = last
    ? ordered
        .map((p) => ({ ...p, value: measured(last, p.key) }))
        .filter((p): p is typeof p & { value: number } => p.value !== undefined)
        .filter((p, _, all) => all.length <= MAX_BOUNDARIES || p.value > 0)
        .sort((a, b) => (ordered.length <= MAX_BOUNDARIES ? 0 : b.value - a.value))
        .slice(0, MAX_BOUNDARIES)
    : [];
  return (
    <Section
      title="Boundary length"
      aside={
        <span id="sample-count" className="text-xs text-muted-foreground">
          {samples.length} samples{samples.length > 0 ? ` · ${annealed ? 'annealed' : 'raw'}` : ''}
        </span>
      }
    >
      {last ? (
        <div className="flex flex-col gap-2">
          {shown.map((b) => (
            <div key={b.key} className="flex flex-col gap-1">
              <div className="flex justify-between text-xs">
                <span>{b.label}</span>
                <span className="font-mono tabular-nums">{b.value.toFixed(3)}</span>
              </div>
              <div className="h-1 overflow-hidden rounded-full bg-muted">
                <div className="h-full" style={{ width: `${(100 * b.value).toFixed(1)}%`, background: b.color }} />
              </div>
            </div>
          ))}
          <p className="text-[11px] text-muted-foreground">At t = {formatTime(last.mcs)} MCS, fractions of total boundary length.</p>
        </div>
      ) : (
        <p className="text-xs text-muted-foreground">Measured at the protocol's sample times once the run starts.</p>
      )}
    </Section>
  );
}
