import { Recording } from '@/services/recording';
import type { RecordedFrame } from '@/models/replay.model';
import type { SimulationController } from '@/simulation/controller';
import type { FramePayload, RecordPayload, SimulationStatus } from '@/models/simulation.model';
import { canReplay, isEnded } from '@/state/run/run.selectors';

import type { ActionSink } from './action-sink';
import type { ViewService } from './view.service';

export const REPLAY_FPS = 30;

/** The recording of the open run, and replaying it on the lattice canvas. */
export class ReplayService {
  readonly recording: Recording;
  private replayIndex: number | null = null;
  private replayRaf = 0;
  private recordedQueued = false;

  /** `status` and `live` read the run: its status and its last live frame. */
  constructor(
    controller: SimulationController,
    private readonly sink: ActionSink,
    private readonly view: () => ViewService,
    private readonly status: () => SimulationStatus,
    private readonly live: () => FramePayload | null,
  ) {
    this.recording = new Recording({
      onIntervalChange: (interval) => {
        controller.setRecordInterval(interval);
      },
    });
  }

  /** True while a recorded state is on screen instead of the live one. */
  get replaying(): boolean {
    return this.replayIndex !== null;
  }

  /** The state on screen: the replayed one, else the live one. */
  shownFrame(): RecordedFrame | FramePayload | null {
    return (this.replayIndex !== null ? this.recording.frames[this.replayIndex] : this.live()) ?? null;
  }

  /** Keeps a state the worker recorded. */
  record(record: RecordPayload): void {
    this.recording.add(record);
    this.queueRecorded();
  }

  /** A new run: the recording starts again. */
  clear(): void {
    this.exitReplay();
    this.recording.clear();
  }

  /** Shows the recorded state at or before `mcs` (scrubbing the timeline). */
  seek(mcs: number): void {
    const status = this.status();
    if (!canReplay(status) || this.recording.length === 0) {
      return;
    }
    this.stopPlayback();
    const index = this.recording.indexAt(mcs);
    const last = this.recording.length - 1;
    // Scrubbing to the newest state of a run that can still advance returns to the live view.
    if (index === last && !isEnded(status)) {
      this.exitReplay();
      return;
    }
    this.show(index);
  }

  /** Plays the recording back from the start (or from the current replay position). */
  toggleReplay(): void {
    if (this.replayRaf) {
      this.stopPlayback();
      return;
    }
    const n = this.recording.length;
    if (!canReplay(this.status()) || n === 0) {
      return;
    }
    if (this.replayIndex === null || this.replayIndex >= n - 1) {
      this.show(0);
    }
    this.sink.dispatch({ type: 'replay/playing', playing: true });
    let lastTick = performance.now();
    let carry = 0;
    const loop = (now: number): void => {
      carry += ((now - lastTick) / 1000) * REPLAY_FPS;
      lastTick = now;
      const advance = Math.floor(carry);
      if (advance > 0) {
        carry -= advance;
        const next = Math.min(this.recording.length - 1, (this.replayIndex ?? 0) + advance);
        this.show(next);
        if (next >= this.recording.length - 1) {
          this.stopPlayback();
          return;
        }
      }
      this.replayRaf = requestAnimationFrame(loop);
    };
    this.replayRaf = requestAnimationFrame(loop);
  }

  exitReplay(): void {
    this.stopPlayback();
    if (this.replayIndex === null) {
      return;
    }
    this.replayIndex = null;
    const live = this.live();
    if (live) {
      this.view().showFrame(live);
    }
    this.sink.dispatch({ type: 'replay/exit' });
  }

  stopPlayback(): void {
    if (!this.replayRaf) {
      return;
    }
    cancelAnimationFrame(this.replayRaf);
    this.replayRaf = 0;
    this.sink.dispatch({ type: 'replay/playing', playing: false });
  }

  private show(index: number): void {
    const frame = this.recording.frames[index];
    if (!frame) {
      return;
    }
    this.replayIndex = index;
    this.view().showFrame(frame);
    this.sink.dispatch({ type: 'replay/show', index, mcs: frame.mcs });
  }

  /** Recording updates come every MCS; tell React at most once per animation frame. */
  private queueRecorded(): void {
    if (this.recordedQueued) {
      return;
    }
    this.recordedQueued = true;
    requestAnimationFrame(() => {
      this.recordedQueued = false;
      const last = this.recording.frames[this.recording.length - 1];
      this.sink.dispatch({ type: 'run/recorded', count: this.recording.length, lastMcs: last?.mcs ?? 0, interval: this.recording.interval });
    });
  }
}
