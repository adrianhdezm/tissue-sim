/** The recorded states of a run, for replay and video. */

export interface RecordedFrame {
  mcs: number;
  lattice: Uint16Array | Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
}
