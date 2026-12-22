import { useMemo } from 'react';
import { CartesianGrid, Line, LineChart, ReferenceLine, ResponsiveContainer, Tooltip, XAxis, YAxis } from 'recharts';

import { Card, CardDescription, CardHeader, CardTitle } from '@/components/ui/card';
import { ChartContainer, ChartTooltipBox, LegendSwatch, type TooltipRow } from '@/components/ui/chart';
import { ToggleGroup, ToggleGroupItem } from '@/components/ui/toggle-group';
import { formatCompact, formatInt, formatPercent, formatTime } from '@/lib/format';
import { cn } from '@/lib/utils';
import { agreement, referenceFor } from '@/helpers/reference.helper';
import type { Agreement, Reference } from '@/models/reference.model';
import { useDispatch, useSlice } from '@/state/app-state.context';
import { activeProject } from '@/state/library/library.selectors';
import { boundaryPairs, chartsFor, measured } from '@/helpers/chart.helper';
import type { ChartSpec, TimeAxis } from '@/models/chart.model';

import type { Measurements } from '@/models/project.model';

/** Measurements of the run as charts, with the case-study curves of the same model. */
export function ChartsView() {
  const { samples, annealed } = useSlice('measurements');
  const { axis } = useSlice('view');
  const { examples } = useSlice('engine');
  const project = activeProject(useSlice('library'))?.project ?? null;
  const reference = useMemo(() => referenceFor(project, examples), [project, examples]);
  // The case studies measure annealed copies; raw statistics are not comparable.
  const shownReference = reference && annealed ? reference : null;
  const duration = project?.protocol.simulation_mcs ?? 1;
  const { typeNames } = useSlice('lattice');
  const charts = useMemo(() => chartsFor(typeNames), [typeNames]);
  const [hero, ...rest] = charts;
  return (
    <div className="absolute inset-0 overflow-y-auto bg-panel">
      <div className="mx-auto flex max-w-6xl flex-col gap-4 p-5">
        <Toolbar reference={reference} annealed={annealed} count={samples.length} />
        <Kpis samples={samples} reference={shownReference} types={typeNames} />
        {hero && <RunChart spec={hero} samples={samples} reference={shownReference} axis={axis} duration={duration} height={300} />}
        <div className="grid gap-4 lg:grid-cols-2">
          {rest.map((spec) => (
            <RunChart key={spec.id} spec={spec} samples={samples} reference={shownReference} axis={axis} duration={duration} height={220} />
          ))}
        </div>
      </div>
    </div>
  );
}

function Toolbar({ reference, annealed, count }: { reference: Reference | null; annealed: boolean; count: number }) {
  const dispatch = useDispatch();
  const { axis } = useSlice('view');
  return (
    <div className="flex flex-wrap items-center gap-3">
      <div className="flex min-w-0 flex-1 flex-col">
        <h2 className="text-base font-semibold">Measurements</h2>
        <p className="text-xs text-muted-foreground">
          {count} samples · {annealed ? 'annealed copies (T = 0)' : 'raw lattice'}
          {reference &&
            (annealed
              ? ` · faint wide lines: ${reference.label} (${reference.project})`
              : ' · turn on annealed statistics to compare with the case study')}
        </p>
      </div>
      <ToggleGroup
        id="axis"
        aria-label="Time axis"
        value={[axis]}
        onValueChange={(value: string[]) => {
          const next = value[0] as TimeAxis | undefined;
          if (next) {
            dispatch({ type: 'view/axis', axis: next });
          }
        }}
      >
        <ToggleGroupItem value="log">Log time</ToggleGroupItem>
        <ToggleGroupItem value="linear">Linear time</ToggleGroupItem>
      </ToggleGroup>
    </div>
  );
}

function Kpi({ id, label, value, detail, tone }: { id: string; label: string; value: string; detail: string; tone?: 'good' | 'warn' }) {
  return (
    <Card className="gap-1 p-3.5">
      <span className="text-xs text-muted-foreground">{label}</span>
      <span id={id} className="font-mono text-xl font-semibold tabular-nums">
        {value}
      </span>
      <span className={cn('text-xs text-muted-foreground', tone === 'good' && 'text-emerald-400', tone === 'warn' && 'text-amber-300')}>{detail}</span>
    </Card>
  );
}

function Kpis({ samples, reference, types }: { samples: readonly Measurements[]; reference: Reference | null; types: readonly string[] }) {
  const last = samples.at(-1);
  const first = samples[0];
  // The first heterotypic boundary (dark–light by default), or the first homotypic one with a single type.
  const pairs = boundaryPairs(types);
  const pair = pairs.find((p) => p.kind === 'heterotypic') ?? pairs[0];
  const lastValue = last && pair ? measured(last, pair.key) : undefined;
  const firstValue = first && pair ? measured(first, pair.key) : undefined;
  const pairLabel = pair ? pair.label.charAt(0).toUpperCase() + pair.label.slice(1) : 'Boundary';
  const match = useMemo(() => (reference ? agreement(samples, reference.samples) : null), [samples, reference]);
  return (
    <div className="grid grid-cols-2 gap-3 lg:grid-cols-4">
      <Kpi
        id="kpi-dl"
        label={`${pairLabel} boundary`}
        value={lastValue !== undefined ? lastValue.toFixed(3) : '—'}
        detail={firstValue !== undefined && first ? `from ${firstValue.toFixed(3)} at t = ${formatTime(first.mcs)}` : 'fraction of boundary length'}
      />
      <Kpi id="kpi-energy" label="Energy H" value={last ? formatInt(last.energy_total) : '—'} detail={last ? `at t = ${formatTime(last.mcs)} MCS` : 'total Hamiltonian'} />
      <Kpi id="kpi-acceptance" label="Acceptance" value={last ? formatPercent(last.acceptance_rate) : '—'} detail="accepted / attempted copies" />
      {match ? (
        <Kpi
          id="kpi-agreement"
          label="Case study"
          value={match.compared === 0 ? '—' : `${String(match.identical)} / ${String(match.compared)}`}
          detail={agreementDetail(match)}
          tone={agreementTone(match)}
        />
      ) : (
        <Kpi id="kpi-samples" label="Samples" value={String(samples.length)} detail="at the protocol's sample times" />
      )}
    </div>
  );
}

type Row = Record<string, number> & { x: number };

/** One row per sample time: run values as `<key>`, case-study values as `ref:<key>`. */
function agreementDetail(match: Agreement): string {
  if (match.compared === 0) {
    return 'no common sample times yet';
  }
  if (match.identical === match.compared) {
    return 'samples identical to the case study';
  }
  return `max boundary-fraction difference ${match.maxDifference.toFixed(4)}`;
}

function agreementTone(match: Agreement): 'good' | 'warn' | undefined {
  if (match.compared === 0) {
    return undefined;
  }
  return match.identical === match.compared ? 'good' : 'warn';
}

function chartRows(spec: ChartSpec, samples: readonly Measurements[], reference: Reference | null, axis: TimeAxis): Row[] {
  const rows = new Map<number, Row>();
  const put = (prefix: string, key: string, points: { x: number; y: number }[]) => {
    for (const p of points) {
      if (axis === 'log' && p.x <= 0) {
        continue;
      }
      let row = rows.get(p.x);
      if (!row) {
        row = { x: p.x };
        rows.set(p.x, row);
      }
      row[prefix + key] = p.y;
    }
  };
  for (const series of spec.series) {
    put('', series.key, series.points(samples));
    if (reference) {
      put('ref:', series.key, series.points(reference.samples));
    }
  }
  return [...rows.values()].sort((a, b) => a.x - b.x);
}

function formatY(spec: ChartSpec, v: number): string {
  switch (spec.format) {
    case 'int':
      return formatInt(v);
    case 'fraction':
      return v.toFixed(3);
    case 'decimal':
      return v.toFixed(2);
    case 'percent':
      return formatPercent(v);
  }
}

function formatYTick(spec: ChartSpec, v: number): string {
  if (spec.format === 'int') {
    return formatCompact(Math.abs(v)) === '0' ? '0' : `${v < 0 ? '−' : ''}${formatCompact(Math.abs(v))}`;
  }
  if (spec.format === 'percent') {
    return `${(100 * v).toFixed(0)}%`;
  }
  return spec.format === 'fraction' ? v.toFixed(2) : v.toFixed(1);
}

function logTicks(duration: number): number[] {
  const ticks: number[] = [];
  for (let t = 1; t <= duration; t *= 10) {
    ticks.push(t);
  }
  return ticks;
}

function RunChart({
  spec,
  samples,
  reference,
  axis,
  duration,
  height,
}: {
  spec: ChartSpec;
  samples: readonly Measurements[];
  reference: Reference | null;
  axis: TimeAxis;
  duration: number;
  height: number;
}) {
  const replay = useSlice('replay');
  const rows = useMemo(() => chartRows(spec, samples, reference, axis), [spec, samples, reference, axis]);
  const domain: [number, number] = axis === 'log' ? [1, Math.max(10, duration)] : [0, Math.max(1, duration)];
  const cursor = replay.mcs !== null && (axis === 'linear' || replay.mcs >= 1) ? replay.mcs : null;
  return (
    <Card data-plot={spec.id} data-points={samples.length} aria-label={spec.title}>
      <CardHeader>
        <div className="flex flex-col gap-0.5">
          <CardTitle>{spec.title}</CardTitle>
          <CardDescription>{spec.description}</CardDescription>
        </div>
        <ul className="flex flex-wrap justify-end gap-x-3 gap-y-1 text-xs text-muted-foreground">
          {spec.series.map((s) => (
            <li key={s.key} className="flex items-center gap-1.5">
              <LegendSwatch color={s.color} dashed={s.dashed} />
              {s.label}
            </li>
          ))}
          {reference && (
            <li className="flex items-center gap-1.5">
              <LegendSwatch color="var(--chart-reference)" wide />
              case study
            </li>
          )}
        </ul>
      </CardHeader>
      <ChartContainer style={{ height }}>
        {rows.length === 0 ? (
          <div className="flex h-full items-center justify-center rounded-lg border border-dashed border-border text-xs text-muted-foreground">
            Run the project to measure it.
          </div>
        ) : (
          <ResponsiveContainer width="100%" height="100%">
            <LineChart data={rows} margin={{ top: 6, right: 8, bottom: 0, left: 0 }}>
              <CartesianGrid vertical={false} strokeDasharray="0" />
              <XAxis
                dataKey="x"
                type="number"
                scale={axis === 'log' ? 'log' : 'linear'}
                domain={domain}
                allowDataOverflow
                ticks={axis === 'log' ? logTicks(duration) : undefined}
                tickFormatter={(v: number) => formatCompact(v)}
                tickLine={false}
                axisLine={false}
                fontSize={11}
              />
              <YAxis
                width={44}
                domain={['auto', 'auto']}
                tickFormatter={(v: number) => formatYTick(spec, v)}
                tickLine={false}
                axisLine={false}
                fontSize={11}
              />
              <Tooltip
                cursor={{ stroke: 'var(--color-zinc-600)', strokeWidth: 1 }}
                isAnimationActive={false}
                content={({ active, label }) => {
                  if (!active || typeof label !== 'number') {
                    return null;
                  }
                  const row = rows.find((r) => r.x === label);
                  if (!row) {
                    return null;
                  }
                  const items: TooltipRow[] = [];
                  for (const s of spec.series) {
                    const v = row[s.key];
                    if (v !== undefined) {
                      items.push({ label: s.label, color: s.color, value: formatY(spec, v) });
                    }
                    const r = row[`ref:${s.key}`];
                    if (r !== undefined) {
                      items.push({ label: `${s.label} · case study`, color: s.color, value: formatY(spec, r), muted: true });
                    }
                  }
                  return <ChartTooltipBox title={`t = ${formatTime(label)} MCS`} rows={items} />;
                }}
              />
              {reference &&
                spec.series.map((s) => (
                  <Line
                    key={`ref:${s.key}`}
                    dataKey={`ref:${s.key}`}
                    stroke={s.color}
                    strokeOpacity={0.25}
                    strokeWidth={7}
                    strokeLinecap="round"
                    dot={false}
                    activeDot={false}
                    connectNulls
                    isAnimationActive={false}
                  />
                ))}
              {spec.series.map((s) => (
                <Line
                  key={s.key}
                  dataKey={s.key}
                  stroke={s.color}
                  strokeWidth={2}
                  strokeDasharray={s.dashed ? '5 3' : undefined}
                  dot={false}
                  activeDot={{ r: 4, strokeWidth: 2, stroke: 'var(--card)' }}
                  connectNulls
                  isAnimationActive={false}
                />
              ))}
              {cursor !== null && <ReferenceLine x={cursor} stroke="var(--color-amber-400)" strokeDasharray="3 3" />}
            </LineChart>
          </ResponsiveContainer>
        )}
      </ChartContainer>
    </Card>
  );
}
