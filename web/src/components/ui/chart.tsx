/**
 * shadcn/ui "chart": a themed frame for Recharts. Charts read colours from CSS variables,
 * so series colours and the grid follow the theme.
 */

import type * as React from 'react';

import { cn } from '@/lib/utils';

export function ChartContainer({ className, children, ...props }: React.ComponentProps<'div'>) {
  return (
    <div
      className={cn(
        'w-full text-xs',
        '[&_.recharts-cartesian-axis-tick_text]:fill-muted-foreground [&_.recharts-cartesian-grid_line]:stroke-border',
        '[&_.recharts-reference-line_line]:stroke-zinc-500 [&_.recharts-surface]:outline-none [&_.recharts-wrapper]:outline-none',
        className,
      )}
      {...props}
    >
      {children}
    </div>
  );
}

export interface TooltipRow {
  label: string;
  color: string;
  value: string;
  muted?: boolean;
}

/** The tooltip box (rendered by the chart's Tooltip `content`). */
export function ChartTooltipBox({ title, rows }: { title: string; rows: readonly TooltipRow[] }) {
  return (
    <div className="min-w-40 rounded-lg border border-border bg-popover px-2.5 py-2 text-xs shadow-xl shadow-black/40">
      <div className="mb-1.5 font-medium">{title}</div>
      <div className="flex flex-col gap-1">
        {rows.map((row) => (
          <div key={row.label} className={cn('flex items-center gap-2', row.muted && 'text-muted-foreground')}>
            <span className="size-2 shrink-0 rounded-[2px]" style={{ background: row.color, opacity: row.muted ? 0.5 : 1 }} />
            <span className="flex-1">{row.label}</span>
            <span className="font-mono tabular-nums">{row.value}</span>
          </div>
        ))}
      </div>
    </div>
  );
}

/** Legend entry: a short line in the series colour (dashed for dashed series). */
export function LegendSwatch({ color, dashed = false, wide = false }: { color: string; dashed?: boolean; wide?: boolean }) {
  return (
    <svg width="16" height="8" aria-hidden="true" className="shrink-0">
      <line
        x1="1"
        x2="15"
        y1="4"
        y2="4"
        stroke={color}
        strokeWidth={wide ? 6 : 2}
        strokeOpacity={wide ? 0.3 : 1}
        strokeDasharray={dashed ? '3 2' : undefined}
        strokeLinecap="round"
      />
    </svg>
  );
}
