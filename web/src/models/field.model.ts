/** The fields of the project form: what each one edits and how it is checked. */

import type { Project } from './project.model';

export type FieldValue = number | string | number[];

export type FieldScope = 'meta' | 'model';

/** Tabs of the New project form. */
export type FieldGroup = 'project' | 'lattice' | 'cells' | 'physics' | 'protocol';

export interface FieldSpec {
  id: string;
  label: string;
  group: FieldGroup;
  kind: 'int' | 'float' | 'select' | 'text' | 'textarea' | 'list';
  scope: FieldScope;
  min?: number;
  max?: number;
  step?: number;
  maxLength?: number;
  optional?: boolean;
  unit?: string;
  options?: { value: string; label: string }[];
  help: string;
  get(project: Project): FieldValue;
  set(project: Project, value: FieldValue): void;
}

export type FieldResult = { ok: true; value: FieldValue } | { ok: false; error: string };

/** What the lattice must satisfy for the project's diffusion kernels. */
export interface LatticeRules {
  /** Every dimension must be a multiple of this (1: no constraint). */
  multipleOf: number;
  /** Why, for messages (empty when there is no constraint). */
  reason: string;
  /** Kernel fields need periodic boundaries on every axis. */
  periodic: boolean;
}
