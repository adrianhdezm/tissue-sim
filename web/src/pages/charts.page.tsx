import { ChartsView } from '@/components/charts-view';
import { TimelineBar } from '@/components/timeline-bar';

/** The open project's measurements over time, with the timeline below. */
export function ChartsPage() {
  return (
    <main className="flex min-h-0 flex-1 flex-col">
      <div className="relative min-h-0 flex-1">
        <ChartsView />
      </div>
      <TimelineBar />
    </main>
  );
}
