import './styles/globals.css';

import { StrictMode } from 'react';
import { createRoot } from 'react-dom/client';

import { Router } from './router';
import { TooltipProvider } from './components/ui/tooltip';
import { EngineProvider } from './engine/context';
import { Engine } from './engine/engine';
import { AppStateProvider } from '@/state/app-state.provider';

// One engine (and one simulation worker) for the page, created outside React so that
// StrictMode's double rendering never starts a second worker.
const engine = new Engine();
const connect = engine.connect.bind(engine);

// Space toggles run ⇄ pause, unless the focus is in a control that uses the key.
window.addEventListener('keydown', (event) => {
  if (event.code !== 'Space' || event.repeat || event.ctrlKey || event.metaKey || event.altKey) {
    return;
  }
  const target = event.target instanceof Element ? event.target : null;
  if (target?.closest('input, textarea, button, select, [role="slider"], [role="menu"], [role="dialog"], [contenteditable="true"]')) {
    return;
  }
  event.preventDefault();
  engine.togglePlay();
});

const root = document.getElementById('root');
if (!root) {
  throw new Error('Missing #root element.');
}

createRoot(root).render(
  <StrictMode>
    <EngineProvider engine={engine}>
      <AppStateProvider connect={connect}>
        <TooltipProvider delay={300}>
          <Router />
        </TooltipProvider>
      </AppStateProvider>
    </EngineProvider>
  </StrictMode>,
);
