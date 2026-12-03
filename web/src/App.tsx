import { ChartsView } from './features/ChartsView';
import { Dialogs } from './features/Dialogs';
import { Header, NoticeBar } from './features/Header';
import { EmptyState } from './features/EmptyState';
import { ProjectSidebar } from './features/ProjectSidebar';
import { RunPanel } from './features/RunPanel';
import { TimelineBar } from './features/TimelineBar';
import { TissueView } from './features/TissueView';
import { useSlice } from './state/context';

export function App() {
  const { main } = useSlice('view');
  const { activeId } = useSlice('library');
  const { phase } = useSlice('engine');
  const empty = phase === 'ready' && activeId === null;
  return (
    <div className="flex h-dvh overflow-hidden bg-background text-foreground">
      <ProjectSidebar />
      <div className="flex min-w-0 flex-1 flex-col">
        <Header />
        <NoticeBar />
        {empty ? (
          <EmptyState />
        ) : (
          <main className="flex min-h-0 flex-1 flex-col">
            {main === 'tissue' ? (
              <div className="flex min-h-0 flex-1">
                <div className="relative min-w-0 flex-1">
                  <TissueView />
                </div>
                <RunPanel />
              </div>
            ) : (
              <div className="relative min-h-0 flex-1">
                <ChartsView />
              </div>
            )}
            <TimelineBar />
          </main>
        )}
      </div>
      <Dialogs />
    </div>
  );
}
