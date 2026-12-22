import { RunPanel } from '@/components/run-panel';
import { TimelineBar } from '@/components/timeline-bar';
import { TissueView } from '@/components/tissue-view';

/** The open project's lattice, with the run panel beside it and the timeline below. */
export function TissuePage() {
  return (
    <main className="flex min-h-0 flex-1 flex-col">
      <div className="flex min-h-0 flex-1">
        <div className="relative min-w-0 flex-1">
          <TissueView />
        </div>
        <RunPanel />
      </div>
      <TimelineBar />
    </main>
  );
}
