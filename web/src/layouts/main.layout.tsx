import type { ReactNode } from 'react';

import { Dialogs } from '@/components/dialogs';
import { Header, NoticeBar } from '@/components/header';
import { ProjectSidebar } from '@/components/project-sidebar';

/** What is around every page: the project sidebar, the header, notices and the dialogs. */
export function MainLayout({ children }: { children: ReactNode }) {
  return (
    <div className="flex h-dvh overflow-hidden bg-background text-foreground">
      <ProjectSidebar />
      <div className="flex min-w-0 flex-1 flex-col">
        <Header />
        <NoticeBar />
        {children}
      </div>
      <Dialogs />
    </div>
  );
}
