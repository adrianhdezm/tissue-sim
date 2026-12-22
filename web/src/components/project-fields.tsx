import { LockIcon } from 'lucide-react';

import { Input, Label, Textarea } from '@/components/ui/input';
import { Select } from '@/components/ui/select';
import { cn } from '@/lib/utils';
import { fieldsFor, formatValue } from '@/helpers/field.helper';
import type { FieldGroup, FieldSpec } from '@/models/field.model';

import type { Project } from '@/models/project.model';

/** The fields of a tab for `project` (its cell types decide the adhesion fields). */
export function fieldsOf(group: FieldGroup, project: Project): FieldSpec[] {
  return fieldsFor(project).filter((f) => f.group === group);
}

/** One editable field: label, input (with unit), help or error. */
export function FieldInput({
  spec,
  value,
  error,
  changed = false,
  onChange,
  className,
}: {
  spec: FieldSpec;
  value: string;
  error?: string;
  changed?: boolean;
  onChange: (value: string) => void;
  className?: string;
}) {
  const id = `field-${spec.id}`;
  const describedBy = `help-${spec.id}`;
  let control;
  if (spec.kind === 'select') {
    control = <Select id={id} value={value} options={spec.options ?? []} onValueChange={onChange} aria-invalid={Boolean(error)} />;
  } else if (spec.kind === 'textarea') {
    control = (
      <Textarea
        id={id}
        value={value}
        rows={3}
        maxLength={spec.maxLength}
        aria-invalid={Boolean(error)}
        aria-describedby={describedBy}
        onChange={(e) => {
          onChange(e.target.value);
        }}
      />
    );
  } else {
    const numeric = spec.kind === 'int' || spec.kind === 'float';
    control = (
      <div className="relative">
        <Input
          id={id}
          value={value}
          inputMode={numeric ? 'decimal' : undefined}
          spellCheck={false}
          maxLength={spec.maxLength}
          aria-invalid={Boolean(error)}
          aria-describedby={describedBy}
          className={cn(numeric && 'font-mono', spec.unit && 'pr-14')}
          onChange={(e) => {
            onChange(e.target.value);
          }}
        />
        {spec.unit && <span className="pointer-events-none absolute top-1/2 right-3 -translate-y-1/2 text-xs text-muted-foreground">{spec.unit}</span>}
      </div>
    );
  }
  return (
    <Label htmlFor={spec.kind === 'select' ? undefined : id} className={className}>
      <span className="flex items-center gap-1.5">
        {spec.label}
        {spec.optional && <span className="font-normal text-muted-foreground">optional</span>}
        {changed && <span className="size-1.5 rounded-full bg-amber-400" title="Changed" aria-label="changed" />}
      </span>
      {control}
      {error ? (
        <span id={`error-${spec.id}`} role="alert" className="text-xs font-normal text-destructive">
          {error}
        </span>
      ) : (
        <span id={describedBy} className="text-xs font-normal text-muted-foreground">
          {spec.help}
        </span>
      )}
    </Label>
  );
}

/** Read-only values of a field group (a project's fixed model). */
export function FieldValues({ project, group, title }: { project: Project; group: FieldGroup; title: string }) {
  return (
    <section className="flex flex-col gap-2">
      <h3 className="flex items-center gap-1.5 text-xs font-medium text-muted-foreground">
        <LockIcon className="size-3" />
        {title}
      </h3>
      <dl className="grid grid-cols-[1fr_auto] gap-x-4 gap-y-1.5 rounded-lg border border-border px-3 py-2.5 text-[13px]">
        {fieldsOf(group, project).map((spec) => {
          const raw = spec.get(project);
          const text = spec.options?.find((o) => o.value === raw)?.label ?? formatValue(raw);
          return (
            <div key={spec.id} className="contents">
              <dt className="text-muted-foreground">{spec.label}</dt>
              <dd id={`value-${spec.id}`} className="text-right font-mono tabular-nums">
                {text === '' ? '—' : text}
                {spec.unit && text !== '' ? <span className="ml-1 text-muted-foreground">{spec.unit}</span> : null}
              </dd>
            </div>
          );
        })}
      </dl>
    </section>
  );
}
