/** One context per service, so each component asks only for the services it uses. */

import { createContext } from 'react';

import type { RunService } from '@/services/run.service';
import type { ReplayService } from '@/services/replay.service';
import type { ViewService } from '@/services/view.service';
import type { ProjectService } from '@/services/project.service';
import type { ExportService } from '@/services/export.service';

export const RunServiceContext = createContext<RunService | null>(null);
export const ReplayServiceContext = createContext<ReplayService | null>(null);
export const ViewServiceContext = createContext<ViewService | null>(null);
export const ProjectServiceContext = createContext<ProjectService | null>(null);
export const ExportServiceContext = createContext<ExportService | null>(null);
