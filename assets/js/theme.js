/* Shared Spectrology appearance controls and runtime-aware links to local raster tools. */
(() => {
  const key = 'spectrology-theme';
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

  function setLocalToolsAvailable(available, info = null) {
    document.documentElement.classList.toggle('local-runtime-ready', available);
    document.querySelectorAll('a[href*="processing.html"], a[href*="mapping.html"]').forEach(link => {
      link.hidden = !available;
    });
    const hasLocalService = info?.service === 'spectrology-local';
    document.documentElement.classList.toggle('local-service-ready', hasLocalService);
    document.querySelectorAll('a[href*="trait-prediction.html"]').forEach(link => {
      link.hidden = !hasLocalService;
    });
    const badge = document.querySelector('#localEngineStatus');
    if (!badge) return;
    badge.hidden = !available;
    if (available) {
      badge.textContent = `Local tools · Rasterio ${info.rasterio.version} ↗`;
      badge.title = 'The Spectrology local service is running. Open local preparation and full-resolution mapping tools.';
    }
  }

  function init() {
    setTheme(document.documentElement.dataset.theme || initial);
    document.querySelector('#themeToggle')?.addEventListener('click', () => {
      setTheme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark');
    });

    // The static browser app can run CSV-based PLSR, but cannot start Python.
    // Hide all local-only navigation until the launcher service confirms Rasterio.
    setLocalToolsAvailable(false);
    if (location.protocol === 'file:') return;
    fetch('/api/health', { cache: 'no-store' }).then(response => {
      if (!response.ok) throw new Error('unavailable');
      return response.json();
    }).then(info => {
      const ready = info.service === 'spectrology-local' && Boolean(info.rasterio?.available);
      setLocalToolsAvailable(ready, info);
    }).catch(() => setLocalToolsAvailable(false));
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init, { once: true });
  else init();
})();
