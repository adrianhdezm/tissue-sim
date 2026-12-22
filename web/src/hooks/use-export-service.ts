import { use } from 'react';

import type { ExportService } from '@/services/export.service';

import { ExportServiceContext } from './services.context';

/** Downloads of the open project and its run. */
export function useExportService(): ExportService {
  const service = use(ExportServiceContext);
  if (!service) {
    throw new Error('useExportService must be used inside <ServicesProvider>.');
  }
  return service;
}
