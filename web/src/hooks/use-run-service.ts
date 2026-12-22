import { use } from 'react';

import type { RunService } from '@/services/run.service';

import { RunServiceContext } from './services.context';

/** The run of the open project: run, pause, step, stop, restart and the playback settings. */
export function useRunService(): RunService {
  const service = use(RunServiceContext);
  if (!service) {
    throw new Error('useRunService must be used inside <ServicesProvider>.');
  }
  return service;
}
