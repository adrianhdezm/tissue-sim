import { Toggle as TogglePrimitive } from '@base-ui/react/toggle';
import { ToggleGroup as ToggleGroupPrimitive } from '@base-ui/react/toggle-group';
import type * as React from 'react';

import { cn } from '@/lib/utils';

/** Single-choice segmented control (shadcn/ui "toggle-group"). */
export function ToggleGroup({ className, ...props }: React.ComponentProps<typeof ToggleGroupPrimitive>) {
  return <ToggleGroupPrimitive className={cn('flex gap-0.5 rounded-[9px] bg-muted p-[3px]', className)} {...props} />;
}

export function ToggleGroupItem({ className, ...props }: React.ComponentProps<typeof TogglePrimitive>) {
  return (
    <TogglePrimitive
      className={cn(
        'h-7 flex-1 rounded-md px-2.5 whitespace-nowrap text-[13px] font-medium text-muted-foreground outline-none transition-colors hover:text-foreground focus-visible:ring-2 focus-visible:ring-ring/60 data-pressed:bg-zinc-700 data-pressed:text-foreground',
        className,
      )}
      {...props}
    />
  );
}
