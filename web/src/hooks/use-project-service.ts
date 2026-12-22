import { use } from 'react';

import type { ProjectService } from '@/services/project.service';

import { ProjectServiceContext } from './services.context';

/** The projects of the library: open, create, change, delete, and check a project in the engine. */
export function useProjectService(): ProjectService {
  const service = use(ProjectServiceContext);
  if (!service) {
    throw new Error('useProjectService must be used inside <ServicesProvider>.');
  }
  return service;
}
