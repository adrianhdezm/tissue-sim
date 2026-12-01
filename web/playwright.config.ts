import { defineConfig, devices } from '@playwright/test';

// Browser integration tests run against the production build served by `vite preview`.
export default defineConfig({
  testDir: './e2e',
  timeout: 120_000,
  expect: { timeout: 60_000 },
  fullyParallel: false,
  retries: process.env.CI ? 1 : 0,
  reporter: process.env.CI ? 'github' : 'list',
  use: {
    baseURL: 'http://localhost:4173/tissue-sim/',
    trace: 'retain-on-failure',
  },
  projects: [{ name: 'chromium', use: { ...devices['Desktop Chrome'] } }],
  webServer: {
    command: 'pnpm exec vite preview',
    url: 'http://localhost:4173/tissue-sim/',
    reuseExistingServer: !process.env.CI,
    timeout: 60_000,
  },
});
