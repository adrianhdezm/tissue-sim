/** A lattice on screen: the frames the renderers draw and how they colour them. */

import type { FieldName } from './project.model';

export type ColorMode = 'type' | 'cell' | 'grayscale' | FieldMode;

/** Colour by a morphogenesis field (only for projects that have it). */
export type FieldMode = 'activator' | 'sam';

export interface LatticeFrame {
  /** Row-major cell ids (0 = medium). */
  lattice: Uint32Array | Uint16Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  /** A hexagonal lattice: the rows are √3/2 apart and the even ones half a site right. */
  hex?: boolean;
  /** Morphogenesis fields sampled at every site (live frames of such projects only). */
  fields?: Partial<Record<FieldName, Float32Array>>;
}

export interface VolumeFrame {
  /** Cell ids, index `(z · height + y) · width + x` (0 = medium). */
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  depth: number;
}

/** How a 3D lattice is shown: three orthogonal slices, or the 3D view of the cells. */
export type VolumeView = 'slices' | 'volume';

/** The side slices of a 3D lattice: xz (width × depth) and yz (height × depth). */
export type SideAxis = 'xz' | 'yz';
