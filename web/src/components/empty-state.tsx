import { FolderPlusIcon } from 'lucide-react';

import { Button } from '@/components/ui/button';
import { useDispatch } from '@/state/app-state.context';

/** Shown when every project has been deleted. */
export function EmptyState() {
  const dispatch = useDispatch();
  return (
    <div className="flex flex-1 flex-col items-center justify-center gap-4 p-8 text-center">
      <div className="flex size-12 items-center justify-center rounded-xl border border-border bg-card">
        <FolderPlusIcon className="size-5 text-muted-foreground" />
      </div>
      <div className="flex flex-col gap-1">
        <h2 className="text-base font-semibold">No projects</h2>
        <p className="max-w-80 text-sm text-muted-foreground">Create a project from parameters or import a project file (YAML).</p>
      </div>
      <Button
        onClick={() => {
          dispatch({ type: 'dialog/open', dialog: { kind: 'new', startFrom: null } });
        }}
      >
        New project
      </Button>
    </div>
  );
}
