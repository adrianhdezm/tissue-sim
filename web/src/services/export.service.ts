import { download } from '@/lib/download';
import { exportMetadata, slug, toCsv } from '@/helpers/export.helper';
import type { PifStore } from '@/services/pif.service';
import { createZip } from '@/lib/zip';
import { exportVideo, supportedVideoType } from '@/renderers/video.renderer';
import type { SimulationController } from '@/simulation/controller';
import type { Project } from '@/models/project.model';
import type { SnapshotPayload } from '@/models/simulation.model';
import { framePng } from '@/renderers/lattice.renderer';
import type { LatticeFrame } from '@/models/lattice.model';

import type { ActionSink } from './action-sink';
import { REPLAY_FPS, type ReplayService } from './replay.service';
import type { RunService } from './run.service';
import type { ViewService } from './view.service';

const APP_VERSION = typeof __APP_VERSION__ === 'string' ? __APP_VERSION__ : '0.0.0';

/** The file name of a PIF path (`a/b.pif` → `b.pif`). */
function pifFileName(path: string): string {
  return path.split(/[\\/]/).pop() || 'initial.pif';
}

/** The xy slice on screen of a snapshot (the snapshot itself in 2D). */
function xySlice(snapshot: SnapshotPayload): LatticeFrame {
  if (!snapshot.depth) {
    return snapshot;
  }
  const plane = snapshot.width * snapshot.height;
  const z = snapshot.sliceZ ?? 0;
  return { ...snapshot, lattice: snapshot.lattice.subarray(z * plane, (z + 1) * plane) };
}

/** Downloads of the open project and its run: project file, measurements, images, video and the results zip. */
export class ExportService {
  private videoAbort: AbortController | null = null;

  constructor(
    private readonly controller: SimulationController,
    private readonly pifs: PifStore,
    private readonly sink: ActionSink,
    private readonly run: RunService,
    private readonly replay: ReplayService,
    private readonly view: ViewService,
  ) {}

  async downloadYaml(project: Project): Promise<void> {
    try {
      const yaml = await this.controller.serializeProject(project);
      download(`${slug(project.name)}.yaml`, yaml, 'application/x-yaml');
    } catch (e) {
      this.sink.report('Could not export the project')(e);
    }
  }

  async showYaml(project: Project): Promise<void> {
    try {
      const yaml = await this.controller.serializeProject(project);
      this.sink.dispatch({ type: 'dialog/open', dialog: { kind: 'yaml', yaml } });
    } catch (e) {
      this.sink.report('Could not show the project file')(e);
    }
  }

  async downloadCsv(): Promise<void> {
    try {
      const payload = await this.controller.exportData();
      const tag = payload.annealingMcs > 0 ? 'annealed' : 'raw';
      download(`${this.fileStem()}-measurements-${tag}.csv`, toCsv(payload.columns, payload.samples), 'text/csv');
    } catch (e) {
      this.sink.report('Could not export the measurements')(e);
    }
  }

  async downloadMetadata(): Promise<void> {
    try {
      const payload = await this.controller.exportData();
      download(`${this.fileStem()}-metadata.json`, JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2), 'application/json');
    } catch (e) {
      this.sink.report('Could not export the metadata')(e);
    }
  }

  /** The lattice as displayed (live or replayed), 3 px per site. */
  async downloadPng(): Promise<void> {
    const frame = this.replay.shownFrame();
    if (!frame) {
      return;
    }
    try {
      const blob = await framePng(frame, this.view.colorMode, this.view.outlines);
      download(`${this.fileStem()}-t${frame.mcs.toFixed(0)}.png`, blob);
    } catch (e) {
      this.sink.report('Could not export the image')(e);
    }
  }

  /** The current lattice state (annealed copy) as JSON. */
  async downloadSnapshot(): Promise<void> {
    try {
      const snap = await this.controller.requestSnapshot(true);
      const body = {
        software: 'TissueSim (web)',
        engine_version: this.run.engineVersion,
        project: this.run.current?.project.name,
        width: snap.width,
        height: snap.height,
        ...(snap.depth ? { depth: snap.depth } : {}),
        seed: snap.seed,
        mcs: snap.mcs,
        annealing_mcs: snap.annealingMcs,
        lattice: Array.from(snap.lattice),
        cell_types: Array.from(snap.cellTypes),
        measurements: snap.measurements,
      };
      download(`${this.fileStem()}-snapshot-t${snap.mcs.toFixed(0)}.json`, JSON.stringify(body), 'application/json');
    } catch (e) {
      this.sink.report('Could not export the lattice state')(e);
    }
  }

  async downloadVideo(): Promise<void> {
    const project = this.run.current?.project;
    const { recording } = this.replay;
    if (!project || recording.length === 0 || this.videoAbort) {
      return;
    }
    if (!supportedVideoType()) {
      this.sink.dispatch({ type: 'notice/error', message: 'This browser cannot record WebM video. Try a recent Chrome, Edge or Firefox.' });
      return;
    }
    this.replay.stopPlayback();
    this.videoAbort = new AbortController();
    this.sink.dispatch({ type: 'notice/video', progress: 0 });
    try {
      const blob = await exportVideo([...recording.frames], {
        fps: REPLAY_FPS,
        mode: this.view.colorMode,
        outlines: this.view.outlines,
        title: `${project.name} · seed ${String(project.simulation.seed)}`,
        signal: this.videoAbort.signal,
        onProgress: (progress) => {
          this.sink.dispatch({ type: 'notice/video', progress });
        },
      });
      download(`${this.fileStem()}.webm`, blob);
    } catch (e) {
      if (!(e instanceof DOMException && e.name === 'AbortError')) {
        this.sink.report('Video export failed')(e);
      }
    } finally {
      this.videoAbort = null;
      this.sink.dispatch({ type: 'notice/video', progress: null });
    }
  }

  cancelVideo(): void {
    this.videoAbort?.abort();
  }

  /** Project, measurements, metadata and final state in one .zip. */
  async downloadResults(): Promise<void> {
    try {
      const [payload, snapshot] = await Promise.all([this.controller.exportData(), this.controller.requestSnapshot(false)]);
      // A PIF initial condition goes in the zip next to the project, which names it.
      const project = structuredClone(payload.project);
      const init = project.simulation.initialization;
      if (init.pif !== undefined) {
        init.pif = pifFileName(init.pif);
      }
      const yaml = await this.controller.serializeProject(project);
      const pngBlob = await framePng(xySlice(snapshot), this.view.colorMode, this.view.outlines);
      const pngBuffer = await pngBlob.arrayBuffer();
      const png = new Uint8Array(pngBuffer);
      const stem = this.fileStem();
      const pifEntries = await this.pifEntry(stem);
      const zip = createZip([
        { name: `${stem}/project.yaml`, data: yaml },
        { name: `${stem}/measurements.csv`, data: toCsv(payload.columns, payload.samples) },
        { name: `${stem}/metadata.json`, data: JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2) },
        {
          name: `${stem}/final_state.json`,
          data: JSON.stringify({
            width: snapshot.width,
            height: snapshot.height,
            ...(snapshot.depth ? { depth: snapshot.depth } : {}),
            mcs: snapshot.mcs,
            seed: snapshot.seed,
            lattice: Array.from(snapshot.lattice),
            cell_types: Array.from(snapshot.cellTypes),
            measurements: snapshot.measurements,
          }),
        },
        { name: `${stem}/final_state.png`, data: png },
        ...pifEntries,
      ]);
      download(`${stem}-results.zip`, new Blob([zip as BlobPart], { type: 'application/zip' }));
    } catch (e) {
      this.sink.report('Could not export the results')(e);
    }
  }

  dispose(): void {
    this.videoAbort?.abort();
  }

  /** `<project-slug>-seed<seed>`, the stem of every exported file. */
  private fileStem(project: Project | undefined = this.run.current?.project): string {
    return project ? `${slug(project.name)}-seed${project.simulation.seed}` : 'tissuesim';
  }

  /** The open project's PIF file as a zip entry (none without one). */
  private async pifEntry(stem: string): Promise<{ name: string; data: string }[]> {
    const current = this.run.current;
    const name = current?.project.simulation.initialization.pif;
    const key = current?.pif;
    if (name === undefined || key === undefined) {
      return [];
    }
    const text = await this.pifs.get(key);
    return text === null ? [] : [{ name: `${stem}/${pifFileName(name)}`, data: text }];
  }
}
