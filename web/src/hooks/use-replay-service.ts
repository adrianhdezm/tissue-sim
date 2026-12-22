import { use } from 'react';

import type { ReplayService } from '@/services/replay.service';

import { ReplayServiceContext } from './services.context';

/** The recording of the run: scrubbing the timeline and playing it back. */
export function useReplayService(): ReplayService {
  const service = use(ReplayServiceContext);
  if (!service) {
    throw new Error('useReplayService must be used inside <ServicesProvider>.');
  }
  return service;
}
