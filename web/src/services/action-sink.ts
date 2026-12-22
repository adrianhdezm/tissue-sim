import type { Action } from '@/state/app-state';

export type Dispatch = (action: Action) => void;

export function errorText(e: unknown): string {
  return e instanceof Error ? e.message : String(e);
}

/**
 * Where the services send their actions: the reducer's dispatch once React has connected it.
 * Actions sent before that wait in a queue.
 */
export class ActionSink {
  private dispatchFn: Dispatch | null = null;
  private readonly queued: Action[] = [];

  /** Connects the reducer's dispatch; returns the disconnect function. */
  readonly connect = (dispatch: Dispatch): (() => void) => {
    this.dispatchFn = dispatch;
    const waiting = this.queued.splice(0);
    for (const action of waiting) {
      dispatch(action);
    }
    return () => {
      if (this.dispatchFn === dispatch) {
        this.dispatchFn = null;
      }
    };
  };

  dispatch(action: Action): void {
    if (this.dispatchFn) {
      this.dispatchFn(action);
    } else {
      this.queued.push(action);
    }
  }

  /** A handler that shows an error as a notice, after `prefix`. */
  report(prefix: string): (e: unknown) => void {
    return (e) => {
      this.dispatch({ type: 'notice/error', message: `${prefix}: ${errorText(e)}` });
    };
  }
}
