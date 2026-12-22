import type { ReactNode } from 'react';
import {
  EllipsisIcon,
  FileCodeIcon,
  FileJsonIcon,
  FilmIcon,
  FolderIcon,
  GitBranchIcon,
  ImageIcon,
  LineChartIcon,
  PackageIcon,
  PlusIcon,
  SlidersHorizontalIcon,
  Trash2Icon,
  UploadIcon,
} from 'lucide-react';

import { buttonVariants } from '@/components/ui/button';
import { Menu, MenuContent, MenuGroup, MenuItem, MenuLabel, MenuSeparator, MenuSub, MenuSubContent, MenuSubTrigger, MenuTrigger } from '@/components/ui/menu';
import { Tooltip } from '@/components/ui/tooltip';
import { cn } from '@/lib/utils';
import { useProjectService } from '@/hooks/use-project-service';
import { useExportService } from '@/hooks/use-export-service';
import { useDispatch, useSlice } from '@/state/app-state.context';
import { initials } from '@/state/library/library';
import type { StoredProject } from '@/models/library.model';
import { isEnded } from '@/state/run/run.selectors';

import { Logo } from './logo';

const APP_VERSION = __APP_VERSION__;

export function ProjectSidebar() {
  const { sidebarOpen } = useSlice('view');
  return (
    <aside
      aria-label="Projects"
      className={cn(
        'flex h-full shrink-0 flex-col overflow-hidden border-r border-border bg-sidebar transition-[width] duration-200',
        sidebarOpen ? 'w-68' : 'w-14',
      )}
    >
      {sidebarOpen ? <ExpandedSidebar /> : <CollapsedSidebar />}
    </aside>
  );
}

function useProjectsState() {
  const library = useSlice('library');
  const { phase } = useSlice('engine');
  return { library, ready: phase === 'ready' };
}

function ExpandedSidebar() {
  const { library, ready } = useProjectsState();
  const dispatch = useDispatch();
  const projectService = useProjectService();
  return (
    <>
      <div className="flex h-14 shrink-0 items-center gap-2.5 px-4">
        <Logo className="size-5.5" />
        <span className="text-[15px] font-semibold">TissueSim</span>
        <span className="rounded-full border border-border px-1.5 text-[11px] text-muted-foreground">v{APP_VERSION}</span>
      </div>
      <div className="shrink-0 px-3 pb-3">
        <button
          type="button"
          disabled={!ready}
          onClick={() => {
            dispatch({ type: 'dialog/open', dialog: { kind: 'new', startFrom: null } });
          }}
          className="flex h-8 w-full items-center gap-2 rounded-lg border border-border px-2 text-[13px] font-medium transition-colors hover:bg-accent disabled:opacity-50"
        >
          <PlusIcon className="size-4" />
          New project
        </button>
      </div>
      <nav aria-label="Project list" className="flex min-h-0 flex-1 flex-col gap-0.5 overflow-y-auto px-2 pb-3">
        <div className="flex items-center justify-between px-2 py-1 text-xs font-medium text-muted-foreground">
          Projects
          <span className="font-mono text-[11px] text-zinc-500">{library.projects.length}</span>
        </div>
        {library.projects.map((stored) => (
          <ProjectRow
            key={stored.id}
            stored={stored}
            active={stored.id === library.activeId}
            parentName={library.projects.find((p) => p.id === stored.parentId)?.project.name ?? null}
            onOpen={() => {
              projectService.openProject(stored);
            }}
          />
        ))}
      </nav>
    </>
  );
}

function ProjectRow({
  stored,
  active,
  parentName,
  onOpen,
}: {
  stored: StoredProject;
  active: boolean;
  parentName: string | null;
  onOpen: () => void;
}) {
  const name = stored.project.name;
  const Icon = stored.parentId ? GitBranchIcon : FolderIcon;
  return (
    <div className={cn('group/row relative flex h-8 items-center rounded-lg hover:bg-accent', active && 'bg-accent')}>
      <button
        type="button"
        onClick={onOpen}
        aria-current={active ? 'page' : undefined}
        title={parentName ? `${name} (adapted from ${parentName})` : name}
        className={cn('flex h-8 min-w-0 flex-1 items-center gap-2 rounded-lg px-2 text-left text-[13px]', active ? 'font-medium text-foreground' : 'text-zinc-300')}
      >
        <Icon className={cn('size-[15px] shrink-0', active ? 'text-foreground' : 'text-zinc-500')} />
        <span className="truncate">{name}</span>
      </button>
      {active && <ProjectMenu stored={stored} />}
    </div>
  );
}

/** Actions of the open project: configuration, adapt, export, delete. */
function ProjectMenu({ stored }: { stored: StoredProject }) {
  const dispatch = useDispatch();
  const exportService = useExportService();
  const run = useSlice('run');
  const { videoProgress } = useSlice('notice');
  const hasRun = run.projectId === stored.id && run.status !== 'initializing' && run.status !== 'loading' && run.status !== 'error';
  const canVideo = hasRun && run.status !== 'running' && run.recorded.count > 0 && videoProgress === null;
  return (
    <Menu>
      <MenuTrigger
        aria-label={`Actions for ${stored.project.name}`}
        className={cn(buttonVariants({ variant: 'ghost', size: 'icon-xs' }), 'mr-1 text-zinc-300 hover:bg-zinc-700 data-popup-open:bg-zinc-700')}
      >
        <EllipsisIcon />
      </MenuTrigger>
      <MenuContent align="end" className="w-56">
        <MenuItem
          onClick={() => {
            dispatch({ type: 'dialog/open', dialog: { kind: 'config' } });
          }}
        >
          <SlidersHorizontalIcon />
          Configuration
        </MenuItem>
        <MenuItem
          onClick={() => {
            dispatch({ type: 'dialog/open', dialog: { kind: 'new', startFrom: stored.id } });
          }}
        >
          <GitBranchIcon />
          Adapt…
        </MenuItem>
        <MenuSeparator />
        <MenuSub>
          <MenuSubTrigger>
            <UploadIcon />
            Export
          </MenuSubTrigger>
          <MenuSubContent className="w-60">
            <MenuGroup>
              <MenuLabel>Project</MenuLabel>
              <ExportItem icon={<FileCodeIcon />} label="Project file" format="YAML" onClick={() => exportService.downloadYaml(stored.project)} />
            </MenuGroup>
            <MenuSeparator />
            <MenuGroup>
              <MenuLabel>Results</MenuLabel>
            <ExportItem icon={<LineChartIcon />} label="Measurements" format="CSV" disabled={!hasRun} onClick={() => exportService.downloadCsv()} />
            <ExportItem icon={<FileJsonIcon />} label="Run metadata" format="JSON" disabled={!hasRun} onClick={() => exportService.downloadMetadata()} />
            <ExportItem icon={<ImageIcon />} label="Lattice image" format="PNG" disabled={!hasRun} onClick={() => exportService.downloadPng()} />
            <ExportItem icon={<FileJsonIcon />} label="Lattice state" format="JSON" disabled={!hasRun} onClick={() => exportService.downloadSnapshot()} />
            <ExportItem icon={<FilmIcon />} label="Replay video" format="WebM" disabled={!canVideo} onClick={() => exportService.downloadVideo()} />
            </MenuGroup>
            <MenuSeparator />
            <ExportItem
              icon={<PackageIcon />}
              label={isEnded(run.status) ? 'All results' : 'All results so far'}
              format="ZIP"
              disabled={!hasRun}
              onClick={() => exportService.downloadResults()}
            />
          </MenuSubContent>
        </MenuSub>
        <MenuSeparator />
        <MenuItem
          variant="destructive"
          onClick={() => {
            dispatch({ type: 'dialog/open', dialog: { kind: 'delete', id: stored.id } });
          }}
        >
          <Trash2Icon />
          Delete project…
        </MenuItem>
      </MenuContent>
    </Menu>
  );
}

function ExportItem({
  icon,
  label,
  format,
  disabled = false,
  onClick,
}: {
  icon: ReactNode;
  label: string;
  format: string;
  disabled?: boolean;
  onClick: () => void;
}) {
  return (
    <MenuItem disabled={disabled} onClick={onClick}>
      {icon}
      <span className="flex-1">{label}</span>
      <span className="font-mono text-[11px] text-zinc-500">{format}</span>
    </MenuItem>
  );
}

function CollapsedSidebar() {
  const { library, ready } = useProjectsState();
  const dispatch = useDispatch();
  const projectService = useProjectService();
  return (
    <div className="flex h-full flex-col items-center gap-2 py-4">
      <Logo className="size-5.5" />
      <Tooltip content="New project" side="right">
        <button
          type="button"
          aria-label="New project"
          disabled={!ready}
          onClick={() => {
            dispatch({ type: 'dialog/open', dialog: { kind: 'new', startFrom: null } });
          }}
          className="mt-3.5 flex size-9 items-center justify-center rounded-lg border border-border hover:bg-accent disabled:opacity-50"
        >
          <PlusIcon className="size-4" />
        </button>
      </Tooltip>
      <div className="my-1.5 h-px w-6 bg-border" />
      <div className="flex min-h-0 flex-col items-center gap-2 overflow-y-auto">
        {library.projects.map((stored) => {
          const active = stored.id === library.activeId;
          return (
            <Tooltip key={stored.id} content={stored.project.name} side="right">
              <button
                type="button"
                aria-label={stored.project.name}
                aria-current={active ? 'page' : undefined}
                onClick={() => {
                  projectService.openProject(stored);
                }}
                className={cn(
                  'flex size-9 shrink-0 items-center justify-center rounded-lg border bg-background font-mono text-[11px] font-semibold text-zinc-300 hover:bg-accent',
                  active ? 'border-zinc-400' : 'border-border',
                )}
              >
                {initials(stored.project.name)}
              </button>
            </Tooltip>
          );
        })}
      </div>
    </div>
  );
}
