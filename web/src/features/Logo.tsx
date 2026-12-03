import { cn } from '@/lib/utils';

/** Two dark and two light "cells". */
export function Logo({ className }: { className?: string }) {
  return (
    <svg viewBox="0 0 16 16" aria-hidden="true" className={cn('size-5 shrink-0', className)}>
      <rect width="8" height="8" rx="1.5" fill="var(--chart-dark)" />
      <rect x="8" y="8" width="8" height="8" rx="1.5" fill="var(--chart-dark)" />
      <rect x="8" width="8" height="8" rx="1.5" fill="var(--chart-light)" />
      <rect y="8" width="8" height="8" rx="1.5" fill="var(--chart-light)" />
    </svg>
  );
}
