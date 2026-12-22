import { expect, test } from '@playwright/test';

test('Enter in a field creates the project (without running it)', async ({ page }) => {
  await page.goto('./');
  await expect(page.locator('#status')).toHaveText('Ready');
  await page.getByRole('button', { name: 'New project' }).click();
  await page.locator('#group-lattice').click();
  await page.locator('#field-width').fill('2');
  await page.locator('#field-width').press('Enter');
  // Invalid: nothing is submitted.
  await expect(page.getByRole('dialog')).toBeVisible();
  await page.locator('#field-width').fill('80');
  await page.locator('#field-height').fill('80');
  await page.locator('#group-cells').click();
  await page.locator('#field-cells').fill('64');
  await page.locator('#field-name').fill('by-enter');
  await page.locator('#field-name').press('Enter');
  await expect(page.getByRole('dialog')).toHaveCount(0);
  await expect(page.locator('#project-name')).toHaveText('by-enter');
  await expect(page.locator('#status')).toHaveText('Ready');
});

test('Enter in a detail saves it', async ({ page }) => {
  await page.goto('./');
  await expect(page.locator('#status')).toHaveText('Ready');
  await page.locator('[aria-label^="Actions for"]').click();
  await page.getByRole('menuitem', { name: 'Configuration' }).click();
  await expect(page.locator('#btn-save-details')).toBeDisabled();
  await page.locator('#field-name').fill('renamed');
  await page.locator('#field-name').press('Enter');
  await expect(page.locator('#project-name')).toHaveText('renamed');
  await expect(page.locator('#btn-save-details')).toBeDisabled();
});
