import { MainLayout } from '@/layouts/main.layout';
import { ChartsPage } from '@/pages/charts.page';
import { TissuePage } from '@/pages/tissue.page';
import { WelcomePage } from '@/pages/welcome.page';
import { useSlice } from '@/state/app-state.context';

/** Picks the page from the state: the app has no URLs, so the layout is mounted once and only the page changes. */
export function Router() {
  const { main } = useSlice('view');
  const { activeId } = useSlice('library');
  const { phase } = useSlice('engine');
  return <MainLayout>{currentPage(phase === 'ready' && activeId === null, main)}</MainLayout>;
}

function currentPage(empty: boolean, main: 'tissue' | 'charts') {
  if (empty) {
    return <WelcomePage />;
  }
  return main === 'tissue' ? <TissuePage /> : <ChartsPage />;
}
