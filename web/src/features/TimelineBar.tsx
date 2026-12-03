import { Slider } from '@base-ui/react/slider';
import type { ReactElement } from 'react';
import {
  ChartLineIcon,
  GaugeIcon,
  GridIcon,
  PauseIcon,
  PlayIcon,
  RotateCcwIcon,
  SquareIcon,
  StepForwardIcon,
  TvMinimalPlayIcon,
} from 'lucide-react';

import { Button } from '@/components/ui/button';
import { Menu, MenuContent, MenuGroup, MenuLabel, MenuRadioGroup, MenuRadioItem, MenuSeparator, MenuTrigger } from '@/components/ui/menu';
import { ToggleGroup, ToggleGroupItem } from '@/components/ui/toggle-group';
import { Tooltip } from '@/components/ui/tooltip';
import { formatTime } from '@/lib/format';
import { cn } from '@/lib/utils';
import { useDispatch, useEngine, useSlice } from '@/state/context';
import { type MainView, activeProject, canReplay, isEnded } from '@/state/store';
import { timelinePosition, timelineTime } from '@/visualization/series';

import type { SimulationStatus } from '../simulation/protocol';

const STATUS_LABEL: Record<SimulationStatus, string> = {
  loading: 'Loading',
  initializing: 'Initializing',
  ready: 'Ready',
  running: 'Running',
  paused: 'Paused',
  stopped: 'Stopped',
  completed: 'Completed',
  error: 'Error',
};

const STATUS_DOT: Record<SimulationStatus, string> = {
  loading: 'bg-zinc-500',
  initializing: 'bg-zinc-400 animate-pulse',
  ready: 'bg-zinc-300',
  running: 'bg-emerald-500 animate-pulse',
  paused: 'bg-amber-400',
  stopped: 'bg-zinc-400',
  completed: 'bg-sky-400',
  error: 'bg-rose-500',
};

/** Slider resolution: positions 0 – 1000 on a log (or linear) time axis. */
const RESOLUTION = 1000;

const SPEEDS = [
  { value: 0, label: 'As fast as possible' },
  { value: 1000, label: '1,000 MCS/s' },
  { value: 100, label: '100 MCS/s' },
  { value: 10, label: '10 MCS/s' },
  { value: 1, label: '1 MCS/s' },
];
const STEPS = [1, 10, 100, 1000];

/** The run's time line: transport controls, the (log) time slider, playback and the view switch. */
export function TimelineBar() {
  return (
    <div className="flex shrink-0 flex-col gap-1 border-t border-border bg-background px-3 pt-2.5 pb-2">
      <TimeSlider />
      <div className="flex h-10 items-center gap-1">
        <Transport />
        <Clock />
        <div className="flex-1" />
        <RecordedLabel />
        <PlaybackMenu />
        <ViewSwitch />
      </div>
    </div>
  );
}

function useDuration(): { duration: number; snapshots: number[] } {
  const project = activeProject(useSlice('library'))?.project;
  return { duration: project?.protocol.simulation_mcs ?? 0, snapshots: project?.protocol.snapshot_mcs ?? [] };
}

function TimeSlider() {
  const engine = useEngine();
  const run = useSlice('run');
  const replay = useSlice('replay');
  const { axis } = useSlice('view');
  const { duration, snapshots } = useDuration();
  const scrubbable = canReplay(run.status) && run.recorded.count > 1;
  const shown = replay.mcs ?? run.mcs;
  const position = (mcs: number) => Math.round(RESOLUTION * timelinePosition(mcs, duration, axis));
  const recordedFrom = run.recorded.count > 0 ? position(0) : 0;
  const recordedTo = run.recorded.count > 0 ? position(run.recorded.lastMcs) : 0;
  return (
    <Slider.Root
      value={position(shown)}
      min={0}
      max={RESOLUTION}
      step={1}
      disabled={!scrubbable}
      thumbAlignment="edge"
      onValueChange={(value) => {
        engine.seek(timelineTime(value / RESOLUTION, duration, axis));
      }}
      className="group/slider w-full"
    >
      <Slider.Control className="relative flex h-5 w-full touch-none items-center select-none">
        <Slider.Track id="timeline" className="relative h-1.5 w-full rounded-full bg-muted">
          {/* Recorded part of the run: what can be replayed. */}
          <div
            className="absolute inset-y-0 rounded-full bg-zinc-600"
            style={{ left: `${recordedFrom / 10}%`, width: `${(recordedTo - recordedFrom) / 10}%` }}
          />
          <Slider.Indicator className={cn('rounded-full', replay.mcs !== null ? 'bg-amber-400' : 'bg-foreground')} />
          {snapshots
            .filter((mcs) => mcs > 0 && mcs <= duration)
            .map((mcs) => (
              <span
                key={mcs}
                title={`Snapshot · ${formatTime(mcs)} MCS`}
                className="absolute top-1/2 size-1 -translate-x-1/2 -translate-y-1/2 rounded-full bg-zinc-400"
                style={{ left: `${position(mcs) / 10}%` }}
              />
            ))}
          <Slider.Thumb
            aria-label="Time"
            getAriaValueText={() => `${formatTime(shown)} MCS`}
            className="size-3.5 rounded-full border-2 border-background bg-foreground shadow outline-none focus-visible:ring-2 focus-visible:ring-ring/60 group-data-disabled/slider:hidden"
          />
        </Slider.Track>
      </Slider.Control>
    </Slider.Root>
  );
}

function IconButton({
  id,
  label,
  disabled,
  onClick,
  children,
  variant = 'ghost',
}: {
  id: string;
  label: string;
  disabled?: boolean;
  onClick: () => void;
  children: ReactElement;
  variant?: 'ghost' | 'default' | 'secondary';
}) {
  return (
    <Tooltip content={label}>
      <Button id={id} variant={variant} size="icon-sm" aria-label={label} disabled={disabled} onClick={onClick}>
        {children}
      </Button>
    </Tooltip>
  );
}

function Transport() {
  const engine = useEngine();
  const { status, mcs } = useSlice('run');
  const replay = useSlice('replay');
  const { stepMcs } = useSlice('playback');
  const { count } = useSlice('run').recorded;
  const idle = status === 'ready' || status === 'paused';
  return (
    <div className="flex items-center gap-1">
      {status === 'running' ? (
        <IconButton id="btn-pause" label="Pause" variant="default" onClick={() => { engine.pause(); }}>
          <PauseIcon className="fill-current" />
        </IconButton>
      ) : (
        <IconButton
          id="btn-play"
          label={status === 'paused' ? 'Continue' : isEnded(status) ? 'Run ended — reset to run again' : 'Run'}
          variant="default"
          disabled={!idle}
          onClick={() => { engine.play(); }}
        >
          <PlayIcon className="fill-current" />
        </IconButton>
      )}
      <IconButton id="btn-step" label={`Step ${String(stepMcs)} MCS`} disabled={!idle} onClick={() => { engine.step(stepMcs); }}>
        <StepForwardIcon />
      </IconButton>
      <IconButton id="btn-stop" label="Stop (end the run)" disabled={status !== 'running' && status !== 'paused'} onClick={() => { engine.stop(); }}>
        <SquareIcon />
      </IconButton>
      <IconButton
        id="btn-reset"
        label="Reset to t = 0 (same seed)"
        disabled={status === 'loading' || status === 'initializing' || (status === 'ready' && mcs === 0)}
        onClick={() => { engine.restart(); }}
      >
        <RotateCcwIcon />
      </IconButton>
      <div className="mx-1 h-5 w-px bg-border" />
      <IconButton
        id="btn-replay"
        label={replay.playing ? 'Pause replay' : 'Replay the recorded run'}
        disabled={!canReplay(status) || count < 2}
        onClick={() => { engine.toggleReplay(); }}
      >
        {replay.playing ? <PauseIcon /> : <TvMinimalPlayIcon />}
      </IconButton>
    </div>
  );
}

function Clock() {
  const { status, mcs } = useSlice('run');
  const replay = useSlice('replay');
  const { duration } = useDuration();
  return (
    <div className="ml-2 flex items-center gap-3 text-[13px] whitespace-nowrap">
      <span id="clock" data-mcs={mcs} data-status={status} className="font-mono tabular-nums">
        <span className={cn(replay.mcs !== null && 'text-amber-300')}>t = {formatTime(replay.mcs ?? mcs)}</span>
        <span className="text-muted-foreground"> / {formatTime(duration)} MCS</span>
      </span>
      <span className="flex items-center gap-1.5 rounded-full border border-border px-2 py-0.5 text-xs">
        <span className={cn('size-1.5 rounded-full', STATUS_DOT[status])} />
        <span id="status">{STATUS_LABEL[status]}</span>
      </span>
    </div>
  );
}

function RecordedLabel() {
  const { recorded } = useSlice('run');
  if (recorded.count === 0) return null;
  return (
    <span
      id="timeline-label"
      title={`Replay: recorded up to ${formatTime(recorded.lastMcs)} MCS (${String(recorded.count)} frames, every ${String(recorded.interval)} MCS)`}
      className="mr-2 hidden truncate text-xs whitespace-nowrap text-muted-foreground lg:inline"
    >
      {recorded.count} frames · every {recorded.interval} MCS
    </span>
  );
}

function PlaybackMenu() {
  const engine = useEngine();
  const { speedMcsPerSecond, stepMcs } = useSlice('playback');
  return (
    <Menu>
      <MenuTrigger id="btn-playback" aria-label="Playback settings" title="Playback" render={<Button variant="ghost" size="icon-sm" />}>
        <GaugeIcon />
      </MenuTrigger>
      <MenuContent side="top" align="end" className="w-56">
        <MenuGroup>
          <MenuLabel>Speed</MenuLabel>
          <MenuRadioGroup
            value={String(speedMcsPerSecond)}
            onValueChange={(value: string) => {
              engine.setPlayback({ speedMcsPerSecond: Number(value) });
            }}
          >
            {SPEEDS.map((s) => (
              <MenuRadioItem key={s.value} value={String(s.value)}>
                {s.label}
              </MenuRadioItem>
            ))}
          </MenuRadioGroup>
        </MenuGroup>
        <MenuSeparator />
        <MenuGroup>
          <MenuLabel>Step size</MenuLabel>
          <MenuRadioGroup
            value={String(stepMcs)}
            onValueChange={(value: string) => {
              engine.setPlayback({ stepMcs: Number(value) });
            }}
          >
            {STEPS.map((s) => (
              <MenuRadioItem key={s} value={String(s)} id={`step-${String(s)}`}>
                {formatTime(s)} MCS
              </MenuRadioItem>
            ))}
          </MenuRadioGroup>
        </MenuGroup>
      </MenuContent>
    </Menu>
  );
}

function ViewSwitch() {
  const dispatch = useDispatch();
  const { main } = useSlice('view');
  return (
    <ToggleGroup
      aria-label="Main view"
      value={[main]}
      onValueChange={(value: string[]) => {
        const next = value[0] as MainView | undefined;
        if (next) dispatch({ type: 'view/main', main: next });
      }}
      className="ml-2"
    >
      <ToggleGroupItem value="tissue" id="view-tissue" className="flex items-center gap-1.5 [&_svg]:size-3.5">
        <GridIcon />
        Tissue
      </ToggleGroupItem>
      <ToggleGroupItem value="charts" id="view-charts" className="flex items-center gap-1.5 [&_svg]:size-3.5">
        <ChartLineIcon />
        Charts
      </ToggleGroupItem>
    </ToggleGroup>
  );
}
