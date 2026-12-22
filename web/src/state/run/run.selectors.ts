import type { SimulationStatus } from '@/models/simulation.model';

/** Statuses in which the simulation does not advance and the recording can be replayed. */
export function canReplay(status: SimulationStatus): boolean {
  return status === 'ready' || status === 'paused' || status === 'stopped' || status === 'completed';
}

export function isEnded(status: SimulationStatus): boolean {
  return status === 'stopped' || status === 'completed';
}
