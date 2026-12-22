import { ChartLineIcon, ChevronRightIcon, GridIcon, PanelLeftIcon, XIcon } from 'lucide-react';

import { Button } from '@/components/ui/button';
import { ToggleGroup, ToggleGroupItem } from '@/components/ui/toggle-group';
import { useExportService } from '@/hooks/use-export-service';
import { useDispatch, useSlice } from '@/state/app-state.context';
import { type MainView } from '@/state/view/view.reducer';
import { activeProject } from '@/state/library/library.selectors';

/** Where you are: the sidebar toggle, the open project and the main view switch. */
export function Header() {
  const dispatch = useDispatch();
  const { sidebarOpen } = useSlice('view');
  const project = activeProject(useSlice('library'));
  return (
    <header className="flex h-14 shrink-0 items-center gap-3 border-b border-border px-3">
      <Button
        variant="ghost"
        size="icon-sm"
        aria-label="Toggle project sidebar"
        aria-expanded={sidebarOpen}
        onClick={() => {
          dispatch({ type: 'view/toggleSidebar' });
        }}
      >
        <PanelLeftIcon />
      </Button>
      <div className="h-4.5 w-px bg-border" />
      <nav aria-label="Breadcrumb" className="flex min-w-0 items-center gap-2 text-sm">
        <span className="text-muted-foreground">Projects</span>
        <ChevronRightIcon className="size-3.5 shrink-0 text-zinc-500" />
        <span id="project-name" className="truncate font-mono font-medium">
          {project?.project.name ?? '—'}
        </span>
      </nav>
      {project && <ViewSwitch />}
    </header>
  );
}

/** Tissue (lattice and run panel) or Charts. */
function ViewSwitch() {
  const dispatch = useDispatch();
  const { main } = useSlice('view');
  return (
    <ToggleGroup
      aria-label="Main view"
      value={[main]}
      onValueChange={(value: string[]) => {
        const next = value[0] as MainView | undefined;
        if (next) {
          dispatch({ type: 'view/main', main: next });
        }
      }}
      className="ml-auto"
    >
      <ToggleGroupItem value="tissue" id="view-tissue" className="flex items-center gap-1.5 [&_svg]:size-3.5">
        <GridIcon />
        Tissue
      </ToggleGroupItem>
      <ToggleGroupItem value="charts" id="view-charts" className="flex items-center gap-1.5 [&_svg]:size-3.5">
        <ChartLineIcon />
        Charts
      </ToggleGroupItem>
    </ToggleGroup>
  );
}

/** Errors and long-running exports, under the header. */
export function NoticeBar() {
  const dispatch = useDispatch();
  const exportService = useExportService();
  const { error, videoProgress } = useSlice('notice');
  if (!error && videoProgress === null) {
    return null;
  }
  return (
    <div className="flex shrink-0 flex-col gap-px">
      {error && (
        <div role="alert" id="error-banner" className="flex items-center gap-3 border-b border-rose-500/30 bg-rose-500/10 px-4 py-2 text-[13px] text-rose-200">
          <span className="font-semibold text-rose-300">Error</span>
          <span id="error-text" className="min-w-0 flex-1">
            {error}
          </span>
          <Button
            variant="ghost"
            size="icon-xs"
            aria-label="Dismiss error"
            onClick={() => {
              dispatch({ type: 'notice/error', message: null });
            }}
          >
            <XIcon />
          </Button>
        </div>
      )}
      {videoProgress !== null && (
        <div role="status" className="flex items-center gap-3 border-b border-border bg-panel px-4 py-2 text-[13px]">
          <span>Encoding the replay video…</span>
          <div className="h-1.5 w-40 overflow-hidden rounded-full bg-muted">
            <div className="h-full bg-foreground" style={{ width: `${(100 * videoProgress).toFixed(0)}%` }} />
          </div>
          <span className="font-mono text-xs text-muted-foreground">{(100 * videoProgress).toFixed(0)} %</span>
          <Button
            variant="ghost"
            size="sm"
            className="ml-auto"
            onClick={() => {
              exportService.cancelVideo();
            }}
          >
            Cancel
          </Button>
        </div>
      )}
    </div>
  );
}
