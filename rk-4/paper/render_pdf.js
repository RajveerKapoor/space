// Render paper.html to paper.pdf with the pre-installed Chromium (node render_pdf.js)
const { chromium } = require('playwright');
const path = require('path');
(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage();
  await page.goto('file://' + path.resolve(__dirname, 'paper.html'), { waitUntil: 'load' });
  await page.pdf({ path: path.resolve(__dirname, 'paper.pdf'), format: 'A4', printBackground: true,
                   margin: { top: '16mm', bottom: '16mm', left: '15mm', right: '15mm' } });
  await browser.close();
})();
