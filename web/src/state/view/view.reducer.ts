import type { TimeAxis } from '@/models/chart.model';
import type { ColorMode } from '@/models/lattice.model';

import type { Action } from '@/state/app-state';

export type MainView = 'tissue' | 'charts';

export interface ViewSlice {
  main: MainView;
  sidebarOpen: boolean;
  colorMode: ColorMode;
  outlines: boolean;
  axis: TimeAxis;
}

export type DialogSlice =
  | { kind: 'none' }
  | { kind: 'new'; startFrom: string | null }
  | { kind: 'config' }
  | { kind: 'yaml'; yaml: string }
  | { kind: 'delete'; id: string };

export interface NoticeSlice {
  error: string | null;
  /** Video export progress (0 – 1), `null` when no export runs. */
  videoProgress: number | null;
}

export type ViewAction =
  | { type: 'view/main'; main: MainView }
  | { type: 'view/toggleSidebar' }
  | { type: 'view/colorMode'; mode: ColorMode }
  | { type: 'view/outlines'; on: boolean }
  | { type: 'view/axis'; axis: TimeAxis }
  | { type: 'dialog/open'; dialog: Exclude<DialogSlice, { kind: 'none' }> }
  | { type: 'dialog/close' }
  | { type: 'notice/error'; message: string | null }
  | { type: 'notice/video'; progress: number | null };

export const INITIAL_VIEW: ViewSlice = { main: 'tissue', sidebarOpen: true, colorMode: 'type', outlines: true, axis: 'log' };
export const NO_DIALOG: DialogSlice = { kind: 'none' };
export const INITIAL_NOTICE: NoticeSlice = { error: null, videoProgress: null };

export function viewReducer(state: ViewSlice, action: Action): ViewSlice {
  switch (action.type) {
    case 'view/main':
      return { ...state, main: action.main };
    case 'view/toggleSidebar':
      return { ...state, sidebarOpen: !state.sidebarOpen };
    case 'view/colorMode':
      return { ...state, colorMode: action.mode };
    case 'view/outlines':
      return { ...state, outlines: action.on };
    case 'view/axis':
      return { ...state, axis: action.axis };
    default:
      return state;
  }
}

export function dialogReducer(state: DialogSlice, action: Action): DialogSlice {
  switch (action.type) {
    case 'dialog/open':
      return action.dialog;
    case 'library/remove':
    case 'dialog/close':
      return state.kind === 'none' ? state : NO_DIALOG;
    default:
      return state;
  }
}

export function noticeReducer(state: NoticeSlice, action: Action): NoticeSlice {
  switch (action.type) {
    case 'engine/failed':
      return { ...state, error: action.message };
    case 'notice/error':
      return { ...state, error: action.message };
    case 'notice/video':
      return { ...state, videoProgress: action.progress };
    default:
      return state;
  }
}
