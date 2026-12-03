import { ExpandIcon, MaximizeIcon, ZoomInIcon, ZoomOutIcon } from 'lucide-react';

import { Button } from '@/components/ui/button';
import { Tooltip } from '@/components/ui/tooltip';
import { formatTime } from '@/lib/format';
import { useCanvas, useEngine, useSlice } from '@/state/context';
import { legend } from '@/visualization/palette';

/** The lattice, drawn by the engine's renderer on a canvas React only mounts. */
export function TissueView() {
  const attachCanvas = useCanvas();
  return (
    <div data-tissue className="absolute inset-0 bg-panel">
      <canvas id="lattice" ref={attachCanvas} className="block size-full cursor-grab active:cursor-grabbing" />
      <Legend />
      <ReplayBadge />
      <ZoomControls />
      <InitOverlay />
    </div>
  );
}

function Legend() {
  const { colorMode } = useSlice('view');
  return (
    <ul aria-label="Legend" className="pointer-events-none absolute top-3 left-3 flex flex-col gap-1 rounded-lg border border-border bg-background/80 px-2.5 py-2 text-xs backdrop-blur">
      {legend(colorMode).map(({ label, color }) => (
        <li key={label} className="flex items-center gap-2">
          <span className="size-2.5 rounded-[3px] ring-1 ring-white/15" style={{ background: `rgb(${color.join(',')})` }} />
          {label}
        </li>
      ))}
    </ul>
  );
}

function ReplayBadge() {
  const replay = useSlice('replay');
  if (replay.mcs === null) return null;
  return (
    <div id="replay-badge" className="pointer-events-none absolute top-3 left-1/2 -translate-x-1/2 rounded-full border border-amber-500/40 bg-amber-500/15 px-3 py-1 font-mono text-xs text-amber-200">
      Replay · t = {formatTime(replay.mcs)} MCS
    </div>
  );
}

function ZoomControls() {
  const engine = useEngine();
  const buttons = [
    { label: 'Zoom in', icon: <ZoomInIcon />, run: () => { engine.zoom(1.25); } },
    { label: 'Zoom out', icon: <ZoomOutIcon />, run: () => { engine.zoom(0.8); } },
    { label: 'Fit to view', icon: <MaximizeIcon />, run: () => { engine.fit(); } },
  ];
  return (
    <div className="absolute top-3 right-3 flex flex-col gap-0.5 rounded-lg border border-border bg-background/80 p-0.5 backdrop-blur">
      {buttons.map((b) => (
        <Tooltip key={b.label} content={b.label} side="left">
          <Button variant="ghost" size="icon-sm" aria-label={b.label} onClick={b.run}>
            {b.icon}
          </Button>
        </Tooltip>
      ))}
      <Tooltip content="Full screen" side="left">
        <Button
          variant="ghost"
          size="icon-sm"
          aria-label="Full screen"
          onClick={(e) => {
            const view = e.currentTarget.closest('[data-tissue]');
            if (document.fullscreenElement) void document.exitFullscreen();
            else if (view) void view.requestFullscreen();
          }}
        >
          <ExpandIcon />
        </Button>
      </Tooltip>
    </div>
  );
}

function InitOverlay() {
  const { status, initFraction } = useSlice('run');
  const { phase } = useSlice('engine');
  if (phase === 'failed') {
    return (
      <div className="absolute inset-0 flex items-center justify-center bg-panel/90">
        <p className="max-w-96 text-center text-sm text-muted-foreground">The simulation engine could not start. See the error above.</p>
      </div>
    );
  }
  if (status !== 'loading' && status !== 'initializing') return null;
  const label = status === 'loading' ? 'Starting the simulation engine…' : 'Building the initial condition…';
  return (
    <div role="status" className="absolute inset-0 flex items-center justify-center bg-panel/70">
      <div className="flex w-64 flex-col gap-2 rounded-xl border border-border bg-card p-4">
        <span className="text-[13px]">{label}</span>
        <div className="h-1.5 overflow-hidden rounded-full bg-muted">
          <div className="h-full bg-foreground transition-[width]" style={{ width: `${(100 * (status === 'loading' ? 0 : initFraction)).toFixed(0)}%` }} />
        </div>
        <span className="font-mono text-xs text-muted-foreground">{status === 'initializing' ? `${(100 * initFraction).toFixed(0)} %` : ''}</span>
      </div>
    </div>
  );
}
