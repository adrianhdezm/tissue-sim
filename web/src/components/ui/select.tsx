import { Select as SelectPrimitive } from '@base-ui/react/select';
import { CheckIcon, ChevronsUpDownIcon } from 'lucide-react';

import { cn } from '@/lib/utils';

import { inputClass } from './input';

export interface SelectOption {
  value: string;
  label: string;
}

/** Single-choice select (shadcn/ui "select") on Base UI. */
export function Select({
  id,
  value,
  options,
  onValueChange,
  disabled,
  className,
  'aria-invalid': invalid,
}: {
  id?: string;
  value: string;
  options: readonly SelectOption[];
  onValueChange: (value: string) => void;
  disabled?: boolean;
  className?: string;
  'aria-invalid'?: boolean;
}) {
  return (
    <SelectPrimitive.Root
      items={options}
      value={value}
      disabled={disabled}
      onValueChange={(next) => {
        if (next !== null) {
          onValueChange(next);
        }
      }}
    >
      <SelectPrimitive.Trigger id={id} aria-invalid={invalid} className={cn(inputClass, 'flex items-center justify-between gap-2 text-left', className)}>
        <SelectPrimitive.Value className="truncate" />
        <SelectPrimitive.Icon>
          <ChevronsUpDownIcon className="size-3.5 text-muted-foreground" />
        </SelectPrimitive.Icon>
      </SelectPrimitive.Trigger>
      <SelectPrimitive.Portal>
        <SelectPrimitive.Positioner sideOffset={4} alignItemWithTrigger={false} className="z-50">
          <SelectPrimitive.Popup className="max-h-80 min-w-(--anchor-width) overflow-y-auto rounded-lg border border-border bg-popover p-1 text-popover-foreground shadow-lg shadow-black/40 outline-none transition-opacity data-ending-style:opacity-0 data-starting-style:opacity-0">
            {options.map((option) => (
              <SelectPrimitive.Item
                key={option.value}
                value={option.value}
                className="relative flex h-8 cursor-default items-center gap-2 rounded-md pr-2 pl-7 text-[13px] outline-none select-none data-highlighted:bg-accent"
              >
                <SelectPrimitive.ItemIndicator className="absolute left-2">
                  <CheckIcon className="size-3.5" />
                </SelectPrimitive.ItemIndicator>
                <SelectPrimitive.ItemText>{option.label}</SelectPrimitive.ItemText>
              </SelectPrimitive.Item>
            ))}
          </SelectPrimitive.Popup>
        </SelectPrimitive.Positioner>
      </SelectPrimitive.Portal>
    </SelectPrimitive.Root>
  );
}
