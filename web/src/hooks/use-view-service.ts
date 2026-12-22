import { use } from 'react';

import type { ViewService } from '@/services/view.service';

import { ViewServiceContext } from './services.context';

/** The canvases: colours, outlines, zoom and the slices and 3D view of a 3D lattice. */
export function useViewService(): ViewService {
  const service = use(ViewServiceContext);
  if (!service) {
    throw new Error('useViewService must be used inside <ServicesProvider>.');
  }
  return service;
}
