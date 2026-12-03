import { Tabs as TabsPrimitive } from '@base-ui/react/tabs';
import type * as React from 'react';

import { cn } from '@/lib/utils';

export const Tabs = TabsPrimitive.Root;
export const TabsPanel = TabsPrimitive.Panel;

/** Segmented control look (shadcn/ui "tabs"). `variant="line"` gives underline tabs. */
export function TabsList({
  className,
  variant = 'segmented',
  ...props
}: React.ComponentProps<typeof TabsPrimitive.List> & { variant?: 'segmented' | 'line' }) {
  return (
    <TabsPrimitive.List
      data-variant={variant}
      className={cn(
        'group/tabs inline-flex items-center',
        variant === 'segmented' ? 'gap-0.5 rounded-[9px] bg-muted p-[3px]' : 'gap-5 border-b border-border',
        className,
      )}
      {...props}
    />
  );
}

export function TabsTab({ className, ...props }: React.ComponentProps<typeof TabsPrimitive.Tab>) {
  return (
    <TabsPrimitive.Tab
      className={cn(
        "inline-flex items-center justify-center gap-1.5 text-[13px] font-medium whitespace-nowrap text-muted-foreground outline-none transition-colors hover:text-foreground focus-visible:ring-2 focus-visible:ring-ring/60 data-active:text-foreground data-disabled:opacity-50 [&_svg]:size-3.5",
        'group-data-[variant=segmented]/tabs:h-7 group-data-[variant=segmented]/tabs:rounded-md group-data-[variant=segmented]/tabs:px-3 group-data-[variant=segmented]/tabs:data-active:bg-background group-data-[variant=segmented]/tabs:data-active:shadow-sm',
        'group-data-[variant=line]/tabs:-mb-px group-data-[variant=line]/tabs:h-10 group-data-[variant=line]/tabs:border-b-2 group-data-[variant=line]/tabs:border-transparent group-data-[variant=line]/tabs:px-0.5 group-data-[variant=line]/tabs:text-sm group-data-[variant=line]/tabs:data-active:border-foreground',
        className,
      )}
      {...props}
    />
  );
}
