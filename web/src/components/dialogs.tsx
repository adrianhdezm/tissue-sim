import { CopyIcon } from 'lucide-react';
import { useState } from 'react';

import { Button } from '@/components/ui/button';
import {
  AlertDialog,
  AlertDialogClose,
  AlertDialogContent,
  AlertDialogDescription,
  AlertDialogTitle,
  Dialog,
  DialogBody,
  DialogContent,
  DialogFooter,
  DialogHeader,
  DialogTitle,
} from '@/components/ui/dialog';
import { useProjectService } from '@/hooks/use-project-service';
import { useDispatch, useSlice } from '@/state/app-state.context';

import { ConfigurationDialog } from './configuration-dialog';
import { NewProjectDialog } from './new-project-dialog';

/** The open dialog, as recorded in the store. */
export function Dialogs() {
  const dialog = useSlice('dialog');
  switch (dialog.kind) {
    case 'none':
      return null;
    case 'new':
      return <NewProjectDialog key={dialog.startFrom ?? 'defaults'} startFrom={dialog.startFrom} />;
    case 'config':
      return <ConfigurationDialog />;
    case 'yaml':
      return <YamlDialog yaml={dialog.yaml} />;
    case 'delete':
      return <DeleteDialog id={dialog.id} />;
  }
}

function YamlDialog({ yaml }: { yaml: string }) {
  const dispatch = useDispatch();
  const [copied, setCopied] = useState(false);
  return (
    <Dialog
      open
      onOpenChange={(open) => {
        if (!open) {
          dispatch({ type: 'dialog/close' });
        }
      }}
    >
      <DialogContent className="max-w-2xl">
        <DialogHeader>
          <DialogTitle>Project file</DialogTitle>
        </DialogHeader>
        <DialogBody>
          <pre id="yaml-text" className="max-h-[60vh] overflow-auto rounded-lg border border-border bg-panel p-4 font-mono text-xs leading-relaxed">
            {yaml}
          </pre>
        </DialogBody>
        <DialogFooter>
          <Button
            variant="outline"
            onClick={() => {
              void navigator.clipboard.writeText(yaml).then(() => {
                setCopied(true);
              });
            }}
          >
            <CopyIcon />
            {copied ? 'Copied' : 'Copy'}
          </Button>
          <Button
            onClick={() => {
              dispatch({ type: 'dialog/open', dialog: { kind: 'config' } });
            }}
          >
            Back to configuration
          </Button>
        </DialogFooter>
      </DialogContent>
    </Dialog>
  );
}

function DeleteDialog({ id }: { id: string }) {
  const dispatch = useDispatch();
  const projectService = useProjectService();
  const library = useSlice('library');
  const stored = library.projects.find((p) => p.id === id);
  if (!stored) {
    return null;
  }
  return (
    <AlertDialog
      open
      onOpenChange={(open) => {
        if (!open) {
          dispatch({ type: 'dialog/close' });
        }
      }}
    >
      <AlertDialogContent>
        <AlertDialogTitle>Delete {stored.project.name}?</AlertDialogTitle>
        <AlertDialogDescription>
          The project and its run are removed from this browser. Export the project file first if you may need it again.
        </AlertDialogDescription>
        <div className="flex justify-end gap-2">
          <AlertDialogClose render={<Button variant="outline" />}>Cancel</AlertDialogClose>
          <Button
            id="btn-confirm-delete"
            variant="destructive"
            onClick={() => {
              projectService.deleteProject(id, library);
            }}
          >
            Delete project
          </Button>
        </div>
      </AlertDialogContent>
    </AlertDialog>
  );
}
