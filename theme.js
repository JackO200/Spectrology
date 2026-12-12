/* Shared Canopy appearance controls; the saved choice follows the user across all pages. */
(() => {
  const key = 'canopy-theme';
  let stored = null;
  try { stored = localStorage.getItem(key); } catch {}
  const preferred = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';
  const initial = stored || preferred;
  document.documentElement.dataset.theme = initial;

  function setTheme(theme) {
    document.documentElement.dataset.theme = theme;
    try { localStorage.setItem(key, theme); } catch {}
    const button = document.querySelector('#themeToggle');
    if (button) {
      const dark = theme === 'dark';
      button.setAttribute('aria-pressed', String(dark));
      button.setAttribute('aria-label', dark ? 'Switch to light mode' : 'Switch to dark mode');
      button.innerHTML = `<span aria-hidden="true">${dark ? '☼' : '◐'}</span> ${dark ? 'Light mode' : 'Dark mode'}`;
    }
    const color = document.querySelector('meta[name="theme-color"]');
    if (color) color.content = theme === 'dark' ? '#17201a' : '#f4f4ed';
  }

  function init() {
    setTheme(document.documentElement.dataset.theme || initial);
    document.querySelector('#themeToggle')?.addEventListener('click', () => {
      setTheme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark');
    });
    const badge = document.querySelector('#localEngineStatus');
    if (!badge) return;
    if (location.protocol === 'file:') {
      badge.textContent = 'Local engine · launch Canopy';
      badge.classList.add('engine-offline');
      return;
    }
    fetch('/api/health', { cache: 'no-store' }).then(response => {
      if (!response.ok) throw new Error('unavailable');
      return response.json();
    }).then(info => {
      badge.textContent = info.rasterio?.available ? 'Local engine · Rasterio ready' : 'Local engine · browser mode';
      badge.classList.toggle('engine-online', Boolean(info.rasterio?.available));
      badge.classList.toggle('engine-offline', !info.rasterio?.available);
      badge.title = info.rasterio?.available ? `Local processing ready · Rasterio ${info.rasterio.version}` : 'Browser analysis is available; install Rasterio to enable large-scene processing.';
    }).catch(() => {
      badge.textContent = 'Browser mode · local tools';
      badge.classList.add('engine-offline');
      badge.title = 'Use the Canopy launcher to start the local Python processing service.';
    });
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init, { once: true });
  else init();
})();
