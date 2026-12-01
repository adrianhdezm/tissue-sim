import { type Page, expect, test } from '@playwright/test';

/** Sets a form field and commits it (fires `change`). */
async function setField(page: Page, id: string, value: string): Promise<void> {
  const input = page.locator(`#field-${id}`);
  await input.fill(value);
  await input.dispatchEvent('change');
}

async function waitStatus(page: Page, text: RegExp): Promise<void> {
  await expect(page.locator('#status')).toHaveText(text);
}

/** A tiny exploration system so browser tests run in seconds. */
async function configureSmall(page: Page, seed = '7'): Promise<void> {
  await page.goto('./');
  await expect(page.locator('#field-width')).toBeVisible();
  await page.locator('label:has(#mode-exploration)').click();
  await setField(page, 'width', '80');
  await setField(page, 'height', '80');
  await setField(page, 'cells', '64');
  await setField(page, 'equilibration', '20');
  await setField(page, 'seed', seed);
  await setField(page, 'max-mcs', '400');
  await page.locator('#btn-apply').click();
  await waitStatus(page, /^Paused · 0 MCS$/);
}

async function clockMcs(page: Page): Promise<number> {
  return Number(await page.locator('#clock').getAttribute('data-mcs'));
}

test('loads the reference preset and equilibrates it in the worker', async ({ page }) => {
  test.setTimeout(180_000);
  await page.goto('./');
  await expect(page.locator('#mode-badge')).toHaveText(/Reproduction/);
  await waitStatus(page, /^Paused · 0 MCS$/);
  await expect(page.locator('#stat-cells')).toHaveText('1,024 (512 / 512)');
  // Published parameters are locked in reproduction mode; implementation defaults are not.
  await expect(page.locator('#field-temperature')).toBeDisabled();
  await expect(page.locator('#field-j-12')).toBeDisabled();
  await expect(page.locator('#field-seed')).toBeEnabled();
});

test('play starts actual computation and pause stops it', async ({ page }) => {
  await configureSmall(page);
  await page.locator('#btn-play').click();
  await expect.poll(() => clockMcs(page)).toBeGreaterThan(5);
  await page.locator('#btn-pause').click();
  await waitStatus(page, /^Paused/);
  const paused = await clockMcs(page);
  await page.waitForTimeout(800);
  expect(await clockMcs(page)).toBe(paused);
  await expect(page.locator('#stat-speed')).not.toHaveText('—');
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
  await waitStatus(page, /^Paused · 0 MCS$/);
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 5 MCS$/);
  expect(await page.locator('#stat-hash').textContent()).toBe(first);
  await setField(page, 'seed', '124');
  await page.locator('#btn-apply').click();
  await waitStatus(page, /^Paused · 0 MCS$/);
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 5 MCS$/);
  expect(await page.locator('#stat-hash').textContent()).not.toBe(first);
});

test('canvas displays the simulated lattice', async ({ page }) => {
  await configureSmall(page);
  const counts = await page.locator('#lattice').evaluate((canvas: HTMLCanvasElement) => {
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
  // Paper palette: both populations are present in roughly equal numbers.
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
  const stream = await download.createReadStream();
  const chunks: Buffer[] = [];
  for await (const chunk of stream) chunks.push(chunk as Buffer);
  const lines = Buffer.concat(chunks).toString('utf8').trim().split('\n');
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
  await expect(page.locator('#error-text')).toHaveText(/Invalid configuration — .*does not fit/);
  // The previous simulation is still usable.
  await page.locator('#btn-step').click();
  await waitStatus(page, /^Paused · 1 MCS$/);
});
