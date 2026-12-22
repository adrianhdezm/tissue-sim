import type { ReactNode } from 'react';

import type { Services } from '@/services/services';

import { ExportServiceContext, ProjectServiceContext, ReplayServiceContext, RunServiceContext, ViewServiceContext } from './services.context';

/** Hands each service of the page to its own context. */
export function ServicesProvider({ services, children }: { services: Services; children: ReactNode }) {
  return (
    <RunServiceContext value={services.run}>
      <ReplayServiceContext value={services.replay}>
        <ViewServiceContext value={services.view}>
          <ProjectServiceContext value={services.projects}>
            <ExportServiceContext value={services.exports}>{children}</ExportServiceContext>
          </ProjectServiceContext>
        </ViewServiceContext>
      </ReplayServiceContext>
    </RunServiceContext>
  );
}
