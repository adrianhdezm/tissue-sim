import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

import { type Download, type Page, expect, test } from '@playwright/test';

async function downloadBytes(download: Download): Promise<Buffer> {
  const chunks: Buffer[] = [];
  for await (const chunk of await download.createReadStream()) {
    chunks.push(chunk as Buffer);
  }
  return Buffer.concat(chunks);
}

async function waitStatus(page: Page, status: string, mcs?: number): Promise<void> {
  await expect(page.locator('#status')).toHaveText(status);
  if (mcs !== undefined) {
    await expect(page.locator('#clock')).toHaveAttribute('data-mcs', String(mcs));
  }
}

async function openApp(page: Page): Promise<void> {
  await page.goto('./');
  await waitStatus(page, 'Ready', 0);
}

/** Fills a field of the New project form, opening its tab first. */
async function fill(page: Page, group: string, values: Record<string, string>): Promise<void> {
  await page.locator(`#group-${group}`).click();
  for (const [id, value] of Object.entries(values)) {
    await page.locator(`#field-${id}`).fill(value);
  }
}

/** A tiny project (80 × 80, 64 cells) so browser tests run in seconds. */
async function createSmall(page: Page, { name = 'small', seed = '7' } = {}): Promise<void> {
  await openApp(page);
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#field-name').fill(name);
  await fill(page, 'lattice', { width: '80', height: '80' });
  await fill(page, 'cells', { cells: '64', equilibration: '20', seed });
  await fill(page, 'protocol', { duration: '400' });
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText(name);
  await waitStatus(page, 'Ready', 0);
}

async function setStep(page: Page, mcs: number): Promise<void> {
  await page.locator('#btn-playback').click();
  await page.locator(`#step-${String(mcs)}`).click();
  await page.keyboard.press('Escape');
}

async function projectMenu(page: Page, item: string | RegExp, submenu?: string): Promise<void> {
  await page.locator('[aria-label^="Actions for"]').click();
  if (submenu) {
    await page.getByRole('menuitem', { name: submenu }).hover();
  }
  await page.getByRole('menuitem', { name: item }).click();
}

test('opens the first example project and builds its initial condition', async ({ page }) => {
  await openApp(page);
  await expect(page.locator('#project-name')).toHaveText('quick-demo');
  await expect(page.locator('#stat-cells')).toHaveText('144 (72 / 72)');
  const projects = page.getByRole('navigation', { name: 'Project list' }).getByRole('button', { name: /^[a-z]/ });
  await expect(projects).toHaveText(['quick-demo', 'cell-sorting-3d', 'graner-glazier-1992-400-cells', 'graner-glazier-1992']);
  await expect(page.locator('#btn-play')).toBeEnabled();
  await expect(page.locator('#btn-stop')).toBeDisabled();
});

test('run, pause, continue and stop drive the run', async ({ page }) => {
  await createSmall(page);
  await page.locator('#btn-play').click();
  await waitStatus(page, 'Running');
  await page.locator('#btn-pause').click();
  await waitStatus(page, 'Paused');
  const paused = Number(await page.locator('#clock').getAttribute('data-mcs'));
  expect(paused).toBeGreaterThan(0);
  await expect(page.locator('#stat-speed')).not.toHaveText('—');
  await page.locator('#btn-play').click();
  await waitStatus(page, 'Running');
  await page.locator('#btn-stop').click();
  await waitStatus(page, 'Stopped');
  await expect(page.locator('#btn-play')).toBeDisabled();
  await expect(page.locator('#btn-step')).toBeDisabled();
  // Reset starts the same project again from t = 0.
  await page.locator('#btn-reset').click();
  await waitStatus(page, 'Ready', 0);
});

test('the run completes at the project duration', async ({ page }) => {
  await createSmall(page);
  await page.locator('#btn-play').click();
  await waitStatus(page, 'Completed', 400);
  await expect(page.locator('#btn-play')).toBeDisabled();
});

test('a step advances exactly the chosen number of MCS', async ({ page }) => {
  await createSmall(page);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 1);
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 11);
});

test('reset reproduces the trajectory; a different seed changes it', async ({ page }) => {
  await createSmall(page);
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
  const first = await page.locator('#stat-hash').textContent();
  await page.locator('#btn-reset').click();
  await waitStatus(page, 'Ready', 0);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
  expect(await page.locator('#stat-hash').textContent()).toBe(first);

  // Adapt: a new project with another seed; the original stays as it is.
  await projectMenu(page, 'Adapt…');
  await expect(page.locator('#field-name')).toHaveValue('small-2');
  await fill(page, 'cells', { seed: '8' });
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText('small-2');
  await waitStatus(page, 'Ready', 0);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
  expect(await page.locator('#stat-hash').textContent()).not.toBe(first);
  await page.getByRole('button', { name: 'small', exact: true }).click();
  await expect(page.locator('#project-name')).toHaveText('small');
  await projectMenu(page, 'Configuration');
  await expect(page.locator('#value-seed')).toHaveText('7');
});

test('canvas displays the simulated lattice', async ({ page }) => {
  await createSmall(page);
  await page.locator('#color-grayscale').click();
  const readCounts = () =>
    page.locator('#lattice').evaluate((canvas: HTMLCanvasElement) => {
      const ctx = canvas.getContext('2d')!;
      const { data } = ctx.getImageData(0, 0, canvas.width, canvas.height);
      let dark = 0;
      let light = 0;
      for (let i = 0; i < data.length; i += 4) {
        const [r, g, b] = [data[i]!, data[i + 1]!, data[i + 2]!];
        if (r === 24 && g === 24 && b === 24) {
          dark++;
        }
        if (r === 208 && g === 208 && b === 208) {
          light++;
        }
      }
      return { dark, light };
    });
  await expect.poll(async () => (await readCounts()).light).toBeGreaterThan(500);
  const counts = await readCounts();
  expect(counts.dark).toBeGreaterThan(500);
  expect(counts.dark / counts.light).toBeGreaterThan(0.5);
  expect(counts.dark / counts.light).toBeLessThan(2);
});

test('charts and CSV export contain measured observations', async ({ page }) => {
  await createSmall(page);
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 20);
  await expect(page.locator('#sample-count')).toHaveText(/annealed/);
  await page.locator('#view-charts').click();
  await expect.poll(async () => Number(await page.locator('[data-plot="internal"]').getAttribute('data-points'))).toBeGreaterThan(5);
  await expect(page.locator('[data-plot="internal"] .recharts-line path').first()).toBeVisible();

  const [download] = await Promise.all([page.waitForEvent('download'), projectMenu(page, /Measurements/, 'Export')]);
  expect(download.suggestedFilename()).toBe('small-seed7-measurements-annealed.csv');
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

test('annealed statistics are chosen before the run advances and stay fixed for it', async ({ page }) => {
  await createSmall(page);
  await expect(page.locator('#sample-count')).toHaveText('1 samples · annealed');
  await page.getByRole('switch', { name: 'Annealed' }).click();
  // The t = 0 sample is taken again, raw.
  await expect(page.locator('#sample-count')).toHaveText('1 samples · raw');
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
  await expect(page.getByRole('switch', { name: 'Annealed' })).toBeDisabled();

  const [download] = await Promise.all([page.waitForEvent('download'), projectMenu(page, /Measurements/, 'Export')]);
  expect(download.suggestedFilename()).toBe('small-seed7-measurements-raw.csv');
  const lines = (await downloadBytes(download)).toString('utf8').trim().split('\n');
  const col = lines[0]!.split(',').indexOf('annealing_mcs');
  expect(lines.slice(1).every((line) => line.split(',')[col] === '0')).toBe(true);
});

test('invalid parameters are reported clearly', async ({ page }) => {
  await openApp(page);
  await page.getByRole('button', { name: 'New project' }).click();
  await fill(page, 'lattice', { width: '2' });
  await expect(page.locator('#error-width')).toHaveText(/≥ 3/);
  await expect(page.locator('#btn-create')).toBeDisabled();
  await page.locator('#field-width').fill('30');
  await expect(page.locator('#error-width')).toHaveCount(0);
  // Rejected by the engine: the cells do not fit on the lattice.
  await fill(page, 'lattice', { height: '30' });
  await fill(page, 'cells', { cells: '900' });
  await page.locator('#btn-create').click();
  await expect(page.locator('#submit-error')).toHaveText(/does not fit/);
  await expect(page.getByRole('dialog')).toBeVisible();
});

test('projects export as YAML and import from files', async ({ page }) => {
  await openApp(page);
  const [download] = await Promise.all([page.waitForEvent('download'), projectMenu(page, 'Project file', 'Export')]);
  expect(download.suggestedFilename()).toBe('quick-demo.yaml');
  const yaml = (await downloadBytes(download)).toString('utf8');
  expect(yaml).toMatch(/^# TissueSim project\nversion: 1\nname: quick-demo\n/);

  const edited = yaml.replace('name: quick-demo', 'name: reopened').replace(/seed: \d+/, 'seed: 99').replace(/temperature: [\d.]+/, 'temperature: 6');
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#tab-import').click();
  await page.locator('#file-input').setInputFiles({ name: 'bad.yaml', mimeType: 'application/x-yaml', buffer: Buffer.from('name: x\nsimulation:\n  temprature: 3\n') });
  await expect(page.locator('#import-error')).toHaveText(/Could not open bad\.yaml: .*temprature/);
  await page.locator('#file-input').setInputFiles({ name: 'reopened.yaml', mimeType: 'application/x-yaml', buffer: Buffer.from(edited) });
  await expect(page.locator('#import-summary')).toContainText('reopened');
  await page.getByRole('button', { name: 'Review all parameters' }).click();
  await page.locator('#group-physics').click();
  await expect(page.locator('#field-temperature')).toHaveValue('6');
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText('reopened');
  await projectMenu(page, 'Configuration');
  await expect(page.locator('#value-seed')).toHaveText('99');
  await expect(page.locator('#value-temperature')).toHaveText('6');

  // Projects persist in the browser.
  await page.reload();
  await expect(page.locator('#project-name')).toHaveText('reopened');
});

test('deleting a project opens the next one', async ({ page }) => {
  await openApp(page);
  await projectMenu(page, 'Delete project…');
  await page.locator('#btn-confirm-delete').click();
  await expect(page.locator('#project-name')).toHaveText('cell-sorting-3d');
  await expect(page.getByRole('button', { name: 'quick-demo', exact: true })).toHaveCount(0);
});

test('a finished run can be replayed and scrubbed', async ({ page }) => {
  await createSmall(page);
  await setStep(page, 10);
  for (const mcs of [10, 20, 30]) {
    await page.locator('#btn-step').click();
    await waitStatus(page, 'Paused', mcs);
  }
  await page.locator('#btn-stop').click();
  await waitStatus(page, 'Stopped', 30);
  await expect(page.locator('#timeline-label')).toHaveAttribute('title', /recorded up to 30 MCS \(31 frames, every 1 MCS\)/);

  await page.locator('#btn-replay').click();
  await expect(page.locator('#replay-badge')).toBeVisible();
  // Playback reaches the end of the recording at 30 fps in about a second.
  await expect(page.locator('#replay-badge')).toHaveText('Replay · t = 30 MCS');
  await expect(page.locator('#btn-replay')).toHaveAttribute('aria-label', 'Replay the recorded run');

  const thumb = page.getByRole('slider', { name: 'Time' });
  await thumb.focus();
  await page.keyboard.press('Home');
  await expect(page.locator('#replay-badge')).toHaveText('Replay · t = 0 MCS');
  // The run's own time is unchanged while replaying.
  await expect(page.locator('#clock')).toHaveAttribute('data-mcs', '30');
});

test('the recording exports as a WebM video and results as a zip', async ({ page }) => {
  await createSmall(page);
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);

  const [video] = await Promise.all([page.waitForEvent('download', { timeout: 30_000 }), projectMenu(page, /Replay video/, 'Export')]);
  expect(video.suggestedFilename()).toBe('small-seed7.webm');
  const webm = await downloadBytes(video);
  expect(webm.length).toBeGreaterThan(1000);
  expect(webm.subarray(0, 4).toString('hex')).toBe('1a45dfa3');

  const [zip] = await Promise.all([page.waitForEvent('download'), projectMenu(page, /All results/, 'Export')]);
  expect(zip.suggestedFilename()).toBe('small-seed7-results.zip');
  const bytes = await downloadBytes(zip);
  expect(bytes.subarray(0, 2).toString()).toBe('PK');
  const text = bytes.toString('latin1');
  for (const name of ['project.yaml', 'measurements.csv', 'metadata.json', 'final_state.json', 'final_state.png']) {
    expect(text).toContain(`small-seed7/${name}`);
  }
});

test('graner-glazier-1992 reproduces the published case study exactly', async ({ page }) => {
  test.setTimeout(300_000);
  const reference = readFileSync(
    fileURLToPath(new URL('../../docs/case-studies/graner-glazier-1992/data/measurements_annealed_seed42.csv', import.meta.url)),
    'utf8',
  ).split('\n');

  await openApp(page);
  await page.getByRole('button', { name: 'graner-glazier-1992', exact: true }).click();
  await expect(page.locator('#project-name')).toHaveText('graner-glazier-1992');
  await waitStatus(page, 'Ready', 0);
  await expect(page.locator('#stat-cells')).toHaveText('1,024 (512 / 512)');
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);

  await page.locator('#view-charts').click();
  await expect(page.locator('#kpi-agreement')).toHaveText(/^(\d+) \/ \1$/);
  await expect(page.locator('#kpi-agreement + span')).toHaveText('samples identical to the case study');

  const [download] = await Promise.all([page.waitForEvent('download'), projectMenu(page, /Measurements/, 'Export')]);
  expect(download.suggestedFilename()).toBe('graner-glazier-1992-seed42-measurements-annealed.csv');
  const lines = (await downloadBytes(download)).toString('utf8').trim().split('\n');
  expect(lines.length).toBeGreaterThan(10);
  expect(lines).toEqual(reference.slice(0, lines.length));
});

test('morphogenesis projects show their fields; plain projects do not offer them', async ({ page }) => {
  await openApp(page);
  await expect(page.locator('#color-activator')).toHaveCount(0);
  await expect(page.locator('#color-sam')).toHaveCount(0);

  const limb = readFileSync(fileURLToPath(new URL('../../projects/izaguirre-2004/izaguirre-2004-limb.yaml', import.meta.url)));
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#tab-import').click();
  await page.locator('#file-input').setInputFiles({ name: 'limb.yaml', mimeType: 'application/x-yaml', buffer: limb });
  await expect(page.locator('#import-summary')).toContainText('izaguirre-2004-limb');
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText('izaguirre-2004-limb');
  await waitStatus(page, 'Ready', 0);
  await expect(page.locator('#stat-cells')).toHaveText(/^113 /);

  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 1);
  // Type colours use a handful of colours; the activator ramp uses many.
  const distinctColours = () =>
    page.locator('#lattice').evaluate((canvas: HTMLCanvasElement) => {
      const { data } = canvas.getContext('2d')!.getImageData(0, 0, canvas.width, canvas.height);
      const seen = new Set<number>();
      for (let i = 0; i < data.length; i += 4) {
        seen.add((data[i]! << 16) | (data[i + 1]! << 8) | data[i + 2]!);
      }
      return seen.size;
    });
  await page.locator('#color-type').click();
  const typeColours = await distinctColours();
  await page.locator('#color-activator').click();
  await expect.poll(distinctColours).toBeGreaterThan(typeColours + 20);
  await expect(page.locator('#color-sam')).toBeVisible();
});

test('a 3D project runs with slices, a type filter, a 3D view, replay and export', async ({ page }) => {
  await openApp(page);
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#field-name').fill('cube');
  await fill(page, 'lattice', { width: '24', height: '20', depth: '16' });
  await fill(page, 'cells', { cells: '27', equilibration: '5', seed: '3' });
  // 27 cells of 40 sites: a centred cube of side 10, clear of the first layers.
  await fill(page, 'physics', { 'target-area': '40' });
  await fill(page, 'protocol', { duration: '40' });
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText('cube');
  await waitStatus(page, 'Ready', 0);

  // Three linked slices; the xy slice starts in the middle layer.
  await expect(page.locator('#slice-xz')).toBeVisible();
  await expect(page.locator('#slice-yz')).toBeVisible();
  await expect(page.getByText('xy · z = 8')).toBeVisible();
  const painted = (id: string) =>
    page.locator(id).evaluate((canvas: HTMLCanvasElement) => {
      const { data } = canvas.getContext('2d')!.getImageData(0, 0, canvas.width, canvas.height);
      let cells = 0;
      // Pixels of the lattice (opaque) that are not the medium.
      for (let i = 0; i < data.length; i += 4) {
        if (data[i + 3] === 255 && (data[i] !== 24 || data[i + 1] !== 24 || data[i + 2] !== 27)) {
          cells++;
        }
      }
      return cells;
    });
  await expect.poll(() => painted('#lattice')).toBeGreaterThan(100);
  await expect.poll(() => painted('#slice-xz')).toBeGreaterThan(100);

  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);

  // Moving the xy slice to an empty layer leaves only the medium.
  await page.locator('#slice-z').fill('0');
  await expect(page.getByText('xy · z = 0')).toBeVisible();
  await expect.poll(() => painted('#lattice')).toBe(0);
  await page.locator('#slice-z').fill('8');
  await expect.poll(() => painted('#lattice')).toBeGreaterThan(100);

  // Hiding both types empties every view.
  await page.getByRole('switch', { name: 'Dark' }).click();
  await page.getByRole('switch', { name: 'Light' }).click();
  await expect.poll(() => painted('#slice-yz')).toBe(0);
  await page.getByRole('switch', { name: 'Dark' }).click();

  // The 3D view draws the faces of the visible (dark) cells.
  await page.locator('#view-volume').click();
  await expect(page.locator('#volume')).toBeVisible();
  await expect.poll(async () => Number(await page.locator('#volume').getAttribute('data-faces'))).toBeGreaterThan(50);
  await page.locator('#view-slices').click();
  await page.getByRole('switch', { name: 'Light' }).click();

  // Replay and export work on the recorded xy slices.
  await page.locator('#btn-stop').click();
  await waitStatus(page, 'Stopped', 10);
  const thumb = page.getByRole('slider', { name: 'Time' });
  await thumb.focus();
  await page.keyboard.press('Home');
  await expect(page.locator('#replay-badge')).toHaveText('Replay · t = 0 MCS');
  const [zip] = await Promise.all([page.waitForEvent('download'), projectMenu(page, /All results/, 'Export')]);
  const text = (await downloadBytes(zip)).toString('latin1');
  expect(text).toContain('cube-seed3/final_state.png');
  expect(text).toContain('"depth":16');

  // Lattices above the browser limit are refused before they reach the engine.
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#field-name').fill('huge');
  await fill(page, 'lattice', { width: '200', height: '200', depth: '200' });
  await expect(page.locator('#error-depth')).toHaveText(/192³/);
  await expect(page.locator('#btn-create')).toBeDisabled();
});

test('imported 3D projects show their own lattice, take their PIF file and run', async ({ page }) => {
  await openApp(page);
  const dir = '../../projects/shirinifard-2009/';
  const tumour = readFileSync(fileURLToPath(new URL(`${dir}shirinifard-2009-no-angiogenesis.yaml`, import.meta.url)));
  const pif = readFileSync(fileURLToPath(new URL(`${dir}TumorVasc3D_180x180x180.pif`, import.meta.url)));
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#tab-import').click();
  await page.locator('#file-input').setInputFiles({ name: 'tumour.yaml', mimeType: 'application/x-yaml', buffer: tumour });
  await expect(page.locator('#import-summary')).toContainText('180 × 180 × 180 (3D)');
  await expect(page.locator('#import-issues')).toContainText('TumorVasc3D_180x180x180.pif');
  await expect(page.locator('#import-large')).toContainText('5,832,000 sites');
  await expect(page.locator('#btn-create')).toBeDisabled();
  await expect(page.locator('#btn-fit-browser')).toHaveCount(0);

  // Every tab shows the imported values, checked against the imported lattice and kernel.
  await page.locator('#btn-review').click();
  await expect(page.locator('#notice-pif')).toBeVisible();
  await expect(page.locator('#field-depth')).toHaveValue('180');
  await expect(page.locator('#error-depth')).toHaveCount(0);
  await page.locator('#field-width').fill('128');
  await expect(page.locator('#error-width')).toContainText('multiple of 3');
  await page.locator('#group-physics').click();
  await expect(page.locator('#field-temperature')).toHaveValue('100');
  await expect(page.getByText('J(normal, normal)')).toBeVisible();
  await expect(page.locator('#notice-physics')).toContainText('diffusing fields (oxygen, vegf_short)');
  await expect(page.locator('#btn-create')).toBeDisabled();

  // With its PIF file the project runs in the browser, and keeps the file after a reload.
  await page.locator('#tab-import').click();
  await page.locator('#pif-input').setInputFiles({ name: 'TumorVasc3D_180x180x180.pif', mimeType: 'text/plain', buffer: pif });
  await expect(page.locator('#import-summary')).toContainText('1,675 from TumorVasc3D_180x180x180.pif');
  await expect(page.locator('#import-issues')).toHaveCount(0);
  await page.locator('#btn-create').click();
  await expect(page.locator('#project-name')).toHaveText('shirinifard-2009-no-angiogenesis');
  await waitStatus(page, 'Ready', 0);
  await expect(page.locator('#stat-cells')).toHaveText('1,675');
  await page.reload();
  await expect(page.locator('#project-name')).toHaveText('shirinifard-2009-no-angiogenesis');
  await waitStatus(page, 'Ready', 0);
  await expect(page.locator('#stat-cells')).toHaveText('1,675');

  // A tiled 3D project that is too large can be fitted to the browser.
  const big = readFileSync(fileURLToPath(new URL('../../projects/cell-sorting-3d.yaml', import.meta.url)), 'utf8')
    .replace('name: cell-sorting-3d', 'name: big-cube')
    .replace(/width: 40/, 'width: 240')
    .replace(/height: 40/, 'height: 240')
    .replace(/depth: 40/, 'depth: 240');
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#tab-import').click();
  await page.locator('#file-input').setInputFiles({ name: 'big.yaml', mimeType: 'application/x-yaml', buffer: Buffer.from(big) });
  await expect(page.locator('#import-issues')).toContainText('192³');
  await page.locator('#btn-fit-browser').click();
  await expect(page.locator('#import-summary')).toContainText('192 × 192 × 192 (3D)');
  await expect(page.locator('#import-fitted')).toContainText('240 × 240 × 240');
  await expect(page.locator('#import-issues')).toHaveCount(0);
});

test('the 3D example runs in the browser', async ({ page }) => {
  await openApp(page);
  await page.getByRole('button', { name: 'cell-sorting-3d' }).click();
  await expect(page.locator('#project-name')).toHaveText('cell-sorting-3d');
  await waitStatus(page, 'Ready', 0);
  await expect(page.getByText('3D lattice · 40 × 40 × 40')).toBeVisible();
  await expect(page.locator('#stat-cells')).toHaveText('216 (108 / 108)');
  await setStep(page, 10);
  await page.locator('#btn-step').click();
  await waitStatus(page, 'Paused', 10);
});
