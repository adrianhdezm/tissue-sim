/**
 * Replay timeline under the lattice: scrub through the recorded states, play them back at
 * a chosen frame rate, return to the live view, and export the recording as a video.
 */

import type { Recording, RecordedFrame } from '../replay/recording';
import { formatMcs } from '../replay/video';

export interface TimelineHandlers {
  /** Show a recorded frame instead of the live simulation. */
  show(frame: RecordedFrame): void;
  /** Return to the live simulation view. */
  live(): void;
  exportVideo(fps: number): void;
}

/** `document.getElementById` that fails loudly; `T` names the expected element type. */
// eslint-disable-next-line @typescript-eslint/no-unnecessary-type-parameters
function byId<T extends HTMLElement = HTMLElement>(id: string): T {
  const el = document.getElementById(id);
  if (!el) throw new Error(`Missing element #${id}`);
  return el as T;
}

export class Timeline {
  private readonly replayButton = byId<HTMLButtonElement>('btn-replay');
  private readonly liveButton = byId<HTMLButtonElement>('btn-live');
  private readonly slider = byId<HTMLInputElement>('timeline');
  private readonly label = byId('timeline-label');
  private readonly fps = byId<HTMLSelectElement>('replay-fps');
  private readonly videoButton = byId<HTMLButtonElement>('btn-export-video');
  private replaying = false;
  private playing = false;
  private index = 0;
  private enabled = false;
  private raf = 0;
  private lastTick = 0;
  private carry = 0;
  private refreshQueued = false;

  constructor(private readonly recording: Recording, private readonly handlers: TimelineHandlers) {
    this.replayButton.addEventListener('click', () => {
      if (this.playing) this.pausePlayback();
      else this.play();
    });
    this.liveButton.addEventListener('click', () => {
      this.exit();
    });
    this.slider.addEventListener('input', () => {
      this.pausePlayback();
      this.seek(Number(this.slider.value));
    });
    this.videoButton.addEventListener('click', () => {
      this.pausePlayback();
      handlers.exportVideo(this.frameRate());
    });
    this.refresh();
  }

  isReplaying(): boolean {
    return this.replaying;
  }

  frameRate(): number {
    return Number(this.fps.value) || 30;
  }

  /** Replay is possible when the simulation is not advancing and something was recorded. */
  setEnabled(enabled: boolean): void {
    this.enabled = enabled;
    if (!enabled && this.replaying) this.exit();
    this.refresh();
  }

  /** Disables the video button while an export runs. */
  setExporting(exporting: boolean): void {
    this.videoButton.disabled = exporting || !this.enabled || this.recording.length === 0;
    this.videoButton.textContent = exporting ? 'Exporting…' : 'Export video';
  }

  /** Re-reads the recording (called when frames are added); throttled to one per frame. */
  refresh(): void {
    if (this.refreshQueued) return;
    this.refreshQueued = true;
    requestAnimationFrame(() => {
      this.refreshQueued = false;
      this.render();
    });
  }

  /** Leaves replay and returns to the live view. */
  exit(): void {
    this.pausePlayback();
    if (!this.replaying) return;
    this.replaying = false;
    this.handlers.live();
    this.render();
  }

  /** Forgets the replay position (new run). */
  reset(): void {
    this.exit();
    this.index = 0;
    this.render();
  }

  private play(): void {
    const n = this.recording.length;
    if (!this.enabled || n === 0) return;
    if (!this.replaying || this.index >= n - 1) this.seek(0);
    this.playing = true;
    this.lastTick = performance.now();
    this.carry = 0;
    this.render();
    const loop = (now: number): void => {
      if (!this.playing) return;
      this.carry += ((now - this.lastTick) / 1000) * this.frameRate();
      this.lastTick = now;
      const advance = Math.floor(this.carry);
      if (advance > 0) {
        this.carry -= advance;
        const next = Math.min(this.recording.length - 1, this.index + advance);
        this.seek(next);
        if (next >= this.recording.length - 1) {
          this.pausePlayback();
          return;
        }
      }
      this.raf = requestAnimationFrame(loop);
    };
    this.raf = requestAnimationFrame(loop);
  }

  private pausePlayback(): void {
    if (!this.playing) return;
    this.playing = false;
    cancelAnimationFrame(this.raf);
    this.render();
  }

  private seek(index: number): void {
    const frame = this.recording.frames[index];
    if (!frame) return;
    this.index = index;
    this.replaying = true;
    this.handlers.show(frame);
    this.render();
  }

  private render(): void {
    const frames = this.recording.frames;
    const n = frames.length;
    const usable = this.enabled && n > 0;
    this.slider.max = String(Math.max(0, n - 1));
    this.slider.disabled = !usable;
    this.replayButton.disabled = !usable;
    this.replayButton.textContent = this.playing ? '❚❚ Pause replay' : '⟲ Replay';
    this.liveButton.disabled = !this.replaying;
    this.videoButton.disabled = !usable || this.videoButton.textContent === 'Exporting…';
    if (this.replaying) this.slider.value = String(this.index);
    else this.slider.value = String(Math.max(0, n - 1));
    const end = frames[n - 1];
    const every = this.recording.interval;
    const detail = n > 0 ? `${n} frame${n === 1 ? '' : 's'}, every ${every} MCS` : 'nothing recorded yet';
    if (this.replaying && frames[this.index]) {
      this.label.textContent = `Replay · t = ${formatMcs(frames[this.index]!.mcs)} / ${formatMcs(end!.mcs)} MCS (${detail})`;
    } else {
      this.label.textContent = end ? `Live · recorded up to ${formatMcs(end.mcs)} MCS (${detail})` : `Live · ${detail}`;
    }
    this.replayButton.closest('.timeline')?.setAttribute('data-mode', this.replaying ? 'replay' : 'live');
  }
}
