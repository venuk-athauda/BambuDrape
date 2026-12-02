import { checkBrowserSupport, showBrowserNotice, unsupportedBrowserMessage } from './browser-support';
import './theme';
document.documentElement.classList.add('orca-parity');
import './styles/tokens.css';
import './styles/primitives.css';
import './app.css';
import './mobile.css';
import './components/controls.css';
import './styles/drape.css';
import { registerServiceWorker } from './sw';

// Boot screen defined inline in index.html so it paints before this module downloads.
// Each call below marks a phase that has actually completed; nothing is invented, so a
// stalled bar means genuinely stalled work. Absent on a stale cached index.html, hence
// the optional chaining.
declare global {
  interface Window {
    __boot?: { set(pct: number, label?: string): void; fail(label: string): void; done(): void };
    __bootMs?: number;
  }
}
const boot = (pct: number, label?: string) => window.__boot?.set(pct, label);

boot(22, 'Loading interface…');

const root = document.getElementById('root')!;
registerServiceWorker();
window.addEventListener('load', () => void import('./build-update').then((m) => m.watchForNewBuild()), { once: true });
if (typeof Worker !== 'undefined') void import('./api/worker').then((m) => m.settingsWorker()).catch(() => {});

boot(38, 'Starting the slicer…');
const main = import('./main');
main.catch(() => {});
void main.then(() => boot(72, 'Preparing your workspace…'), () => {});

boot(52, 'Checking browser support…');
checkBrowserSupport().then(() => {
  main.then((m) => {
    boot(92, 'Almost there…');
    m.start();
    window.__boot?.done();
  }, () => {
    window.__boot?.fail('Couldn\'t finish loading.');
    showBrowserNotice(root,
      'Oops! Drape couldn\'t finish loading. Check your internet connection and reload the page.', 'Oops! Couldn\'t start Drape');
  });
}, (error: unknown) => {
  window.__boot?.fail('This browser isn\'t supported.');
  showBrowserNotice(root, unsupportedBrowserMessage(error instanceof Error ? error.message : String(error)));
});
