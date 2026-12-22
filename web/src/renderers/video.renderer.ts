/**
 * Video export of a recording: each recorded lattice state is drawn on an off-screen canvas
 * (with a caption bar showing the project and the time) and captured with `MediaRecorder`
 * as WebM. Encoding happens in real time, so a 300-frame video at 30 fps takes 10 s.
 */

import type { ColorMode } from '@/models/lattice.model';
import { rasterize } from '@/renderers/lattice.renderer';
import type { RecordedFrame } from '@/models/replay.model';

export interface VideoOptions {
  fps: number;
  mode: ColorMode;
  outlines: boolean;
  /** Text shown on the left of the caption bar (e.g. the project name). */
  title: string;
  /** Longest side of the lattice image in pixels (rounded down to a whole scale). */
  targetSize?: number;
  onProgress?: (fraction: number) => void;
  signal?: AbortSignal;
}

const CAPTION_HEIGHT = 32;

/** WebM MIME types in order of preference; the first one the browser supports is used. */
export const VIDEO_TYPES = ['video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm'] as const;

export function supportedVideoType(): string | null {
  if (typeof MediaRecorder === 'undefined' || typeof HTMLCanvasElement === 'undefined') {
    return null;
  }
  if (!('captureStream' in HTMLCanvasElement.prototype)) {
    return null;
  }
  return VIDEO_TYPES.find((t) => MediaRecorder.isTypeSupported(t)) ?? null;
}

/** Integer pixels per lattice site so that the longest side is close to `target`. */
export function videoScale(width: number, height: number, target: number): number {
  return Math.max(1, Math.floor(target / Math.max(width, height)));
}

/** Formats a time for captions: whole MCS without decimals. */
export function formatMcs(mcs: number): string {
  return Number.isInteger(mcs) ? mcs.toLocaleString('en-US') : mcs.toFixed(2);
}

/** Draws one frame (lattice + caption) onto `ctx`, sized `canvasW × canvasH`. */
export function drawVideoFrame(
  ctx: CanvasRenderingContext2D,
  frame: RecordedFrame,
  options: Pick<VideoOptions, 'mode' | 'outlines' | 'title'>,
  scale: number,
  canvasW: number,
  canvasH: number,
): void {
  const image = rasterize(frame, options.mode, options.outlines, scale);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, canvasW, canvasH);
  ctx.putImageData(image, 0, 0);
  ctx.fillStyle = '#1f2430';
  ctx.fillRect(0, canvasH - CAPTION_HEIGHT, canvasW, CAPTION_HEIGHT);
  ctx.fillStyle = '#ffffff';
  ctx.font = '600 15px Inter, system-ui, sans-serif';
  ctx.textBaseline = 'middle';
  const y = canvasH - CAPTION_HEIGHT / 2;
  ctx.textAlign = 'left';
  ctx.fillText(options.title, 10, y, canvasW * 0.6);
  ctx.textAlign = 'right';
  ctx.fillText(`t = ${formatMcs(frame.mcs)} MCS`, canvasW - 10, y);
}

function wait(ms: number, signal?: AbortSignal): Promise<void> {
  return new Promise((resolve, reject) => {
    if (signal?.aborted) {
      reject(new DOMException('Video export cancelled.', 'AbortError'));
      return;
    }
    const timer = setTimeout(resolve, ms);
    signal?.addEventListener(
      'abort',
      () => {
        clearTimeout(timer);
        reject(new DOMException('Video export cancelled.', 'AbortError'));
      },
      { once: true },
    );
  });
}

/** Encodes `frames` as a WebM video. */
export async function exportVideo(frames: readonly RecordedFrame[], options: VideoOptions): Promise<Blob> {
  const type = supportedVideoType();
  if (!type) {
    throw new Error('This browser cannot record video (MediaRecorder with WebM is not available).');
  }
  const first = frames[0];
  if (!first) {
    throw new Error('Nothing has been recorded yet.');
  }
  const scale = videoScale(first.width, first.height, options.targetSize ?? 720);
  // Even dimensions keep every encoder happy.
  const canvasW = (first.width * scale + 1) & ~1;
  const canvasH = (first.height * scale + CAPTION_HEIGHT + 1) & ~1;
  const canvas = document.createElement('canvas');
  canvas.width = canvasW;
  canvas.height = canvasH;
  const ctx = canvas.getContext('2d');
  if (!ctx) {
    throw new Error('Could not create a drawing surface for the video.');
  }

  const stream = canvas.captureStream(0);
  // `requestFrame` pushes the canvas into a stream created with frame rate 0 (Chrome, Firefox).
  const track = stream.getVideoTracks()[0] as unknown as { requestFrame?: () => void } | undefined;
  const recorder = new MediaRecorder(stream, { mimeType: type, videoBitsPerSecond: 8_000_000 });
  const chunks: Blob[] = [];
  recorder.ondataavailable = (e) => {
    if (e.data.size > 0) {
      chunks.push(e.data);
    }
  };
  const stopped = new Promise<void>((resolve) => {
    recorder.onstop = () => {
      resolve();
    };
  });

  const frameMs = 1000 / options.fps;
  drawVideoFrame(ctx, first, options, scale, canvasW, canvasH);
  recorder.start(1000);
  try {
    for (let i = 0; i < frames.length; i++) {
      drawVideoFrame(ctx, frames[i]!, options, scale, canvasW, canvasH);
      track?.requestFrame?.();
      options.onProgress?.((i + 1) / frames.length);
      await wait(frameMs, options.signal);
    }
    // Hold the last frame for half a second so players do not cut it off.
    await wait(500, options.signal);
  } finally {
    if (recorder.state !== 'inactive') {
      recorder.stop();
    }
    for (const t of stream.getTracks()) {
      t.stop();
    }
  }
  await stopped;
  return new Blob(chunks, { type: 'video/webm' });
}
