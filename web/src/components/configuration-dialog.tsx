import { DownloadIcon, FileCodeIcon, GitBranchIcon } from 'lucide-react';
import { useState } from 'react';

import { Button } from '@/components/ui/button';
import { Dialog, DialogBody, DialogContent, DialogDescription, DialogFooter, DialogHeader, DialogTitle } from '@/components/ui/dialog';
import { GROUPS, applyTexts, field, fieldTexts } from '@/helpers/field.helper';
import { useProjectService } from '@/hooks/use-project-service';
import { useExportService } from '@/hooks/use-export-service';
import { useDispatch, useSlice } from '@/state/app-state.context';
import type { StoredProject } from '@/models/library.model';
import { activeProject } from '@/state/library/library.selectors';

import { FieldInput, FieldValues } from './project-fields';

const META = ['name', 'reference', 'description'] as const;

/** The open project: its details (editable) and its model (fixed; change it with Adapt). */
export function ConfigurationDialog() {
  const dispatch = useDispatch();
  const library = useSlice('library');
  const stored = activeProject(library);
  if (!stored) {
    return null;
  }
  return (
    <Dialog
      open
      onOpenChange={(open) => {
        if (!open) {
          dispatch({ type: 'dialog/close' });
        }
      }}
    >
      <DialogContent className="h-[min(760px,calc(100dvh-4rem))] max-w-2xl">
        <Configuration key={stored.id} stored={stored} />
      </DialogContent>
    </Dialog>
  );
}

function Configuration({ stored }: { stored: StoredProject }) {
  const dispatch = useDispatch();
  const projectService = useProjectService();
  const exportService = useExportService();
  const library = useSlice('library');
  const { project } = stored;
  const initial = fieldTexts(project);
  const [texts, setTexts] = useState<Record<string, string>>(() => Object.fromEntries(META.map((id) => [id, initial[id] ?? ''])));
  const [errors, setErrors] = useState<Record<string, string>>({});
  const parent = library.projects.find((p) => p.id === stored.parentId);
  const dirty = META.some((id) => texts[id] !== initial[id]);

  function save() {
    const result = applyTexts(project, texts);
    if (!result.ok) {
      setErrors(result.errors);
      return;
    }
    if (library.projects.some((p) => p.id !== stored.id && p.project.name === result.project.name)) {
      setErrors({ name: 'A project with this name already exists.' });
      return;
    }
    setErrors({});
    projectService.updateMeta(stored.id, result.project);
  }

  return (
    // A form so Enter in a field saves the details.
    <form
      noValidate
      className="contents"
      onSubmit={(e) => {
        e.preventDefault();
        if (dirty) {
          save();
        }
      }}
    >
      <DialogHeader>
        <DialogTitle>Configuration</DialogTitle>
        <DialogDescription>
          Created {new Date(stored.createdAt).toLocaleDateString()}
          {parent ? ` · adapted from ${parent.project.name}` : ''}. The model is fixed so results stay reproducible; adapt it to change parameters.
        </DialogDescription>
        <div className="mt-3 flex flex-wrap gap-2">
          <Button
            id="btn-adapt"
            size="sm"
            onClick={() => {
              dispatch({ type: 'dialog/open', dialog: { kind: 'new', startFrom: stored.id } });
            }}
          >
            <GitBranchIcon />
            Adapt as new project
          </Button>
          <Button id="btn-view-yaml" size="sm" variant="outline" onClick={() => exportService.showYaml(project)}>
            <FileCodeIcon />
            View YAML
          </Button>
          <Button id="btn-download-yaml" size="sm" variant="outline" onClick={() => exportService.downloadYaml(project)}>
            <DownloadIcon />
            Download YAML
          </Button>
        </div>
      </DialogHeader>
      <DialogBody className="flex flex-col gap-6">
        <section className="flex flex-col gap-4">
          <h3 className="text-xs font-medium text-muted-foreground">Details</h3>
          {META.map((id) => (
            <FieldInput
              key={id}
              spec={field(id)}
              value={texts[id] ?? ''}
              error={errors[id]}
              onChange={(text) => {
                setTexts((t) => ({ ...t, [id]: text }));
              }}
            />
          ))}
        </section>
        <div className="grid grid-cols-2 gap-4">
          {GROUPS.map((g) => (
            <FieldValues key={g.id} project={project} group={g.id} title={g.label} />
          ))}
        </div>
      </DialogBody>
      <DialogFooter>
        <Button
          variant="outline"
          onClick={() => {
            dispatch({ type: 'dialog/close' });
          }}
        >
          Close
        </Button>
        <Button id="btn-save-details" type="submit" disabled={!dirty}>
          Save details
        </Button>
      </DialogFooter>
    </form>
  );
}
