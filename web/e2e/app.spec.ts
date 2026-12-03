import { type Download, type Page, expect, test } from '@playwright/test';

/** Sets a form field and commits it (fires `change`). */
async function setField(page: Page, id: string, value: string): Promise<void> {
  const input = page.locator(`#field-${id}`);
  await input.fill(value);
  await input.dispatchEvent('change');
}

async function waitStatus(page: Page, text: RegExp): Promise<void> {
  await expect(page.locator('#status')).toHaveText(text);
}

/** A tiny system so browser tests run in seconds. */
async function configureSmall(page: Page, seed = '7'): Promise<void> {
  await page.goto('./');
  await waitStatus(page, /^Ready · 0 MCS$/);
  await setField(page, 'width', '80');
  await setField(page, 'height', '80');
  await setField(page, 'cells', '64');
  await setField(page, 'equilibration', '20');
  await setField(page, 'seed', seed);
  await setField(page, 'duration', '400');
  await page.locator('#btn-apply').click();
  await waitStatus(page, /^Ready · 0 MCS$/);
}

async function clockMcs(page: Page): Promise<number> {
  return Number(await page.locator('#clock').getAttribute('data-mcs'));
}

async function downloadBytes(download: Download): Promise<Buffer> {
  const chunks: Buffer[] = [];
  for await (const chunk of await download.createReadStream()) chunks.push(chunk as Buffer);
  return Buffer.concat(chunks);
}

test('opens the first example project and builds its initial condition', async ({ page }) => {
  await page.goto('./');
  await expect(page.locator('#project-name')).toHaveText('quick-demo');
  await waitStatus(page, /^Ready · 0 MCS$/);
  await expect(page.locator('#stat-cells')).toHaveText('144 (72 / 72)');
  await expect(page.locator('#project-modified')).toBeHidden();
  // Every parameter is editable: there is no locked reference mode.
  await expect(page.locator('#field-temperature')).toBeEnabled();
  await expect(page.locator('#field-j-12')).toBeEnabled();
  const examples = await page.locator('#examples option').allTextContents();
  expect(examples).toEqual(expect.arrayContaining(['quick-demo', 'graner-glazier-1992', 'graner-glazier-1992-400-cells']));
  await expect(page.locator('#btn-start')).toBeEnabled();
  await expect(page.locator('#btn-continue')).toBeDisabled();
  await expect(page.locator('#btn-stop')).toBeDisabled();
});

test('start, pause, continue and stop drive the run', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#btn-start').click();
  await expect.poll(() => clockMcs(page)).toBeGreaterThan(5);
  await page.locator('#btn-pause').click();
  await waitStatus(page, /^Paused/);
  const paused = await clockMcs(page);
  await page.waitForTimeout(600);
  expect(await clockMcs(page)).toBe(paused);
  await expect(page.locator('#stat-speed')).not.toHaveText('—');

  await page.locator('#btn-continue').click();
  await expect.poll(() => clockMcs(page)).toBeGreaterThan(paused);
  await page.locator('#btn-stop').click();
  await waitStatus(page, /^Stopped · \d+ MCS$/);
  const stopped = await clockMcs(page);
  await page.waitForTimeout(400);
  expect(await clockMcs(page)).toBe(stopped);
  await expect(page.locator('#btn-continue')).toBeDisabled();
  await expect(page.locator('#btn-step')).toBeDisabled();

  // Start after a stop begins a new run from the initial condition.
  await page.locator('#btn-start').click();
  await waitStatus(page, /^Running/);
  await page.locator('#btn-pause').click();
  await waitStatus(page, /^Paused/);
  expect(await clockMcs(page)).toBeLessThan(stopped + 400);
});

test('the run completes at the project duration', async ({ page }) => {
  await configureSmall(page);
  await setField(page, 'duration', '30');
  await page.locator('#btn-start').click();
  await waitStatus(page, /^Completed · 30 MCS$/);
  await expect(page.locator('#btn-start')).toBeEnabled();
});

test('single step advances exactly the requested number of MCS', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 1 MCS$/);
  expect(await clockMcs(page)).toBe(1);
  await page.locator('#step-size').fill('10');
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 11 MCS$/);
  expect(await clockMcs(page)).toBe(11);
});

test('reset reproduces the trajectory of the requested seed', async ({ page }) => {
  await configureSmall(page, '123');
  await page.locator('#step-size').fill('5');
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 5 MCS$/);
  const first = await page.locator('#stat-hash').textContent();
  await page.locator('#btn-reset').click();
  await waitStatus(page, /^Ready · 0 MCS$/);
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 5 MCS$/);
  expect(await page.locator('#stat-hash').textContent()).toBe(first);
  await setField(page, 'seed', '124');
  await page.locator('#btn-apply').click();
  await waitStatus(page, /^Ready · 0 MCS$/);
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 5 MCS$/);
  expect(await page.locator('#stat-hash').textContent()).not.toBe(first);
});

test('canvas displays the simulated lattice', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#color-mode').selectOption('grayscale');
  // The canvas redraws on the next animation frame.
  const readCounts = () => page.locator('#lattice').evaluate((canvas: HTMLCanvasElement) => {
    const ctx = canvas.getContext('2d')!;
    const { data } = ctx.getImageData(0, 0, canvas.width, canvas.height);
    let dark = 0;
    let light = 0;
    for (let i = 0; i < data.length; i += 4) {
      const [r, g, b] = [data[i]!, data[i + 1]!, data[i + 2]!];
      if (r === 24 && g === 24 && b === 24) dark++;
      if (r === 208 && g === 208 && b === 208) light++;
    }
    return { dark, light };
  });
  await expect.poll(async () => (await readCounts()).light).toBeGreaterThan(500);
  const counts = await readCounts();
  // Grayscale palette: both populations are present in roughly equal numbers.
  expect(counts.dark).toBeGreaterThan(500);
  expect(counts.light).toBeGreaterThan(500);
  expect(counts.dark / counts.light).toBeGreaterThan(0.5);
  expect(counts.dark / counts.light).toBeLessThan(2);
});

test('plots and CSV export contain measured observations', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#step-size').fill('20');
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 20 MCS$/);
  await expect(page.locator('#sample-count')).toHaveText(/annealed/);
  await expect
    .poll(() =>
      page.locator('[data-plot="internal"]').evaluate((el) => {
        const data = (el as unknown as { data?: { x: number[] }[] }).data;
        return data?.[0]?.x.length ?? 0;
      }),
    )
    .toBeGreaterThan(5);

  const [download] = await Promise.all([page.waitForEvent('download'), page.locator('#btn-export-csv').click()]);
  expect(download.suggestedFilename()).toBe('quick-demo-seed7-measurements-annealed.csv');
  const lines = (await downloadBytes(download)).toString('utf8').trim().split('\n');
  const header = lines[0]!.split(',');
  const col = (name: string) => header.indexOf(name);
  expect(lines.length).toBeGreaterThan(10);
  for (const line of lines.slice(1)) {
    const v = line.split(',').map(Number);
    // 1 MCS = 16 × 80 × 80 attempts; fractions sum to 1.
    expect(v[col('attempts')]).toBe(v[col('mcs')]! * 16 * 6400);
    const sum = ['fraction_dark_dark', 'fraction_light_light', 'fraction_dark_light', 'fraction_dark_medium', 'fraction_light_medium']
      .map((c) => v[col(c)]!)
      .reduce((a, b) => a + b, 0);
    expect(sum).toBeCloseTo(1, 9);
    expect(v[col('annealing_mcs')]).toBe(2);
  }
  expect(Number(lines.at(-1)!.split(',')[col('mcs')])).toBe(20);
});

test('invalid parameters are reported clearly', async ({ page }) => {
  await configureSmall(page);
  await setField(page, 'width', '2');
  await expect(page.locator('#error-width')).toHaveText(/≥ 3/);
  await setField(page, 'width', '80');
  await expect(page.locator('#error-width')).toHaveText('');
  // Valid syntax but physically impossible: the Rust engine rejects it in the worker.
  await setField(page, 'cells', '5000');
  await page.locator('#btn-apply').click();
  await expect(page.locator('#error-banner')).toBeVisible();
  await expect(page.locator('#error-text')).toHaveText(/Invalid project — .*does not fit/);
  // The previous simulation is still usable.
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 1 MCS$/);
});

test('projects are saved as YAML and opened from files', async ({ page }) => {
  await configureSmall(page);
  await setField(page, 'name', 'My sorting run');
  await setField(page, 'temperature', '6');
  await expect(page.locator('#project-name')).toHaveText('My sorting run');
  await expect(page.locator('#project-modified')).toBeVisible();

  const [download] = await Promise.all([page.waitForEvent('download'), page.locator('#btn-save').click()]);
  expect(download.suggestedFilename()).toBe('my-sorting-run.yaml');
  const yaml = (await downloadBytes(download)).toString('utf8');
  expect(yaml).toMatch(/^# TissueSim project\nversion: 1\nname: My sorting run\n/);
  expect(yaml).toContain('  temperature: 6.0\n');
  expect(yaml).toContain('    cell_count: 64\n');
  await expect(page.locator('#project-modified')).toBeHidden();

  // Open an edited copy of the file.
  const edited = yaml.replace('name: My sorting run', 'name: reopened').replace('seed: 7', 'seed: 99');
  await page.locator('#file-input').setInputFiles({ name: 'reopened.yaml', mimeType: 'application/x-yaml', buffer: Buffer.from(edited) });
  await expect(page.locator('#project-name')).toHaveText('reopened');
  await expect(page.locator('#field-seed')).toHaveValue('99');
  await expect(page.locator('#field-temperature')).toHaveValue('6');
  await waitStatus(page, /^Ready · 0 MCS$/);

  // Malformed files are rejected with the parser's message; the project stays open.
  await page.locator('#file-input').setInputFiles({ name: 'bad.yaml', mimeType: 'application/x-yaml', buffer: Buffer.from('name: x\nsimulation:\n  temprature: 3\n') });
  await expect(page.locator('#error-text')).toHaveText(/Could not open bad\.yaml: .*temprature/);
  await expect(page.locator('#project-name')).toHaveText('reopened');
});

test('example projects can be opened from the menu', async ({ page }) => {
  await page.goto('./');
  await waitStatus(page, /^Ready · 0 MCS$/);
  await page.locator('#examples').selectOption('graner-glazier-1992-400-cells');
  await expect(page.locator('#project-name')).toHaveText('graner-glazier-1992-400-cells');
  await expect(page.locator('#field-reference')).toHaveValue(/Graner/);
  await expect(page.locator('#field-cells')).toHaveValue('400');
});

test('a finished run can be replayed and scrubbed', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#step-size').fill('30');
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 30 MCS$/);
  await page.locator('#btn-stop').click();
  await waitStatus(page, /^Stopped · 30 MCS$/);
  await expect(page.locator('#timeline-label')).toHaveText(/recorded up to 30 MCS \(31 frames, every 1 MCS\)/);

  await page.locator('#btn-replay').click();
  await expect(page.locator('#timeline-label')).toHaveText(/^Replay/);
  await expect(page.locator('#clock')).toHaveText(/^replay · t = /);
  // Playback reaches the end of the recording at 30 fps in about a second.
  await expect(page.locator('#timeline-label')).toHaveText(/^Replay · t = 30 \/ 30 MCS/);
  await expect(page.locator('#btn-replay')).toHaveText('⟲ Replay');

  await page.locator('#timeline').fill('12');
  await expect(page.locator('#clock')).toHaveText('replay · t = 12 MCS');
  expect(await clockMcs(page)).toBe(12);

  await page.locator('#btn-live').click();
  await expect(page.locator('#clock')).toHaveText('t = 30 MCS');
  await expect(page.locator('#timeline-label')).toHaveText(/^Live/);
});

test('the recording exports as a WebM video and results as a zip', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#step-size').fill('10');
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 10 MCS$/);

  const [video] = await Promise.all([page.waitForEvent('download', { timeout: 30_000 }), page.locator('#btn-export-video').click()]);
  expect(video.suggestedFilename()).toBe('quick-demo-seed7.webm');
  const webm = await downloadBytes(video);
  expect(webm.length).toBeGreaterThan(1000);
  // EBML header of a Matroska/WebM file.
  expect(webm.subarray(0, 4).toString('hex')).toBe('1a45dfa3');

  const [zip] = await Promise.all([page.waitForEvent('download'), page.locator('#btn-export-results').click()]);
  expect(zip.suggestedFilename()).toBe('quick-demo-seed7-results.zip');
  const bytes = await downloadBytes(zip);
  expect(bytes.subarray(0, 2).toString()).toBe('PK');
  const text = bytes.toString('latin1');
  for (const name of ['project.yaml', 'measurements.csv', 'metadata.json', 'final_state.json', 'final_state.png']) {
    expect(text).toContain(`quick-demo-seed7/${name}`);
  }
});
