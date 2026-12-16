import { test, expect } from '@playwright/test';
import catalogue from '../../../public/pipelines.json' with { type: 'json' };
import { BUCKET_URL } from '@components/pipeline/results/s3';

test.describe.configure({ mode: 'parallel' });
// @ts-check

test('latest results use the resolved release in the URL and folder links', async ({ page }) => {
    // Same rule as getStaticPaths in [pipeline]/[version]/results/index.astro: newest non-dev release.
    const release = catalogue.remote_workflows
        .find(({ name }) => name === 'rnaseq')!
        .releases.find(({ tag_name }) => tag_name !== 'dev')!;
    const prefix = `rnaseq/results-${release.tag_sha}/`;
    const resultsPath = `/rnaseq/${release.tag_name}/results/${prefix}`;
    await page.route(`${BUCKET_URL}/**`, async (route) => {
        await route.fulfill({
            contentType: 'application/xml',
            headers: { 'Access-Control-Allow-Origin': '*' },
            body: `<ListBucketResult><CommonPrefixes><Prefix>${prefix}fastqc/</Prefix></CommonPrefixes></ListBucketResult>`,
        });
    });

    await page.goto('/rnaseq/latest/results?source=test#results');
    await expect(page).toHaveURL(new URL(`${resultsPath}?source=test#results`, page.url()).href);
    await expect(page.locator('.tab-bar a[title="results"]')).toHaveClass('nav-link active');
    await expect(page.getByRole('link', { name: 'fastqc/' })).toHaveAttribute('href', `${resultsPath}fastqc/`);

    await page.goto(`/rnaseq/latest/results/rnaseq/results-${'0'.repeat(40)}/`);
    await expect(page).toHaveURL(new URL(resultsPath, page.url()).href);
});

test('pipeline redirect works for /$pipeline-name/results', async ({ page }) => {
    await page.goto('/rnaseq/results/');
    await expect.soft(page.getByRole('link', { name: 'Results' })).toHaveClass('nav-link active');
    // check if SSR works correctly for results
    await page.locator('.list-group-item').nth(1).click();
    await expect.soft(page.locator('.file-browser')).toContainText('fastqc');
    // check if file preview works

    // wait for fastqc/ directory to load
    await page.getByRole('link', { name: 'fastqc/' }).click();
    // wait for file  with suffix fastqc.html to load
    await page
        .getByRole('link', { name: /.*_fastqc\.html$/ })
        .nth(0)
        .click();
    // expect iframe with file preview to be present
    const locator = page.frameLocator('#file-preview iframe');

    // check if file preview is loaded and contains "FastQC Report"
    expect(await locator.locator('html').textContent()).toContain('Per base sequence quality');
});
