/* Small dependency-free Python editor layer: syntax colors, line numbers, and indentation. */
(() => {
  const textarea = document.querySelector('#customScriptEditor');
  const card = document.querySelector('.custom-editor-card');
  const expandButton = document.querySelector('#expandCustomEditor');
  const formatButton = document.querySelector('#formatCustomScript');
  if (!textarea || !card || !expandButton) return;

  const shell = document.createElement('div');
  shell.className = 'custom-editor-shell';
  const gutter = document.createElement('div');
  gutter.className = 'custom-editor-gutter';
  gutter.setAttribute('aria-hidden', 'true');
  const stage = document.createElement('div');
  stage.className = 'custom-editor-stage';
  const highlight = document.createElement('pre');
  highlight.className = 'custom-editor-highlight';
  highlight.setAttribute('aria-hidden', 'true');
  const code = document.createElement('code');
  highlight.append(code);
  textarea.before(shell);
  shell.append(gutter, stage);
  stage.append(highlight, textarea);

  const keywords = new Set(('False None True and as assert async await break class continue def del elif else except finally for from global if import in is lambda nonlocal not or pass raise return try while with yield').split(' '));
  const builtins = new Set(('abs all any bool dict enumerate filter float int len list map max min open print range set sorted str sum tuple zip').split(' '));
  const escape = value => value.replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;');
  function paint(source) {
    const tokenPattern = /#[^\n]*|"""[\s\S]*?"""|'''[\s\S]*?'''|"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|\b\d+(?:\.\d+)?(?:e[+-]?\d+)?\b|\b[A-Za-z_]\w*\b|[^\w\s]+|\s+/gi;
    let html = '', match;
    while ((match = tokenPattern.exec(source))) {
      const token = match[0];
      let kind = '';
      if (token.startsWith('#')) kind = 'comment';
      else if (/^["']/.test(token)) kind = 'string';
      else if (/^\d/.test(token)) kind = 'number';
      else if (keywords.has(token)) kind = 'keyword';
      else if (builtins.has(token)) kind = 'builtin';
      else if (/^[A-Za-z_]\w*$/.test(token) && /\b(?:def|class)\s+$/.test(source.slice(0, match.index))) kind = 'definition';
      else if (/^[A-Za-z_]\w*$/.test(token) && /^\s*\(/.test(source.slice(tokenPattern.lastIndex))) kind = 'function';
      const rendered = escape(token);
      html += kind ? `<span class="py-${kind}">${rendered}</span>` : rendered;
    }
    code.innerHTML = html + (source.endsWith('\n') ? ' ' : '');
    const count = Math.max(1, source.split('\n').length);
    gutter.innerHTML = Array.from({ length: count }, (_, index) => `<span>${index + 1}</span>`).join('');
    highlight.style.width = `${Math.max(stage.clientWidth, textarea.scrollWidth)}px`;
    highlight.style.height = `${Math.max(stage.clientHeight, textarea.scrollHeight)}px`;
  }
  function syncScroll() {
    highlight.style.transform = `translate(${-textarea.scrollLeft}px, ${-textarea.scrollTop}px)`;
    gutter.style.transform = `translateY(${-textarea.scrollTop}px)`;
  }
  textarea.addEventListener('input', () => paint(textarea.value));
  textarea.addEventListener('scroll', syncScroll, { passive: true });
  textarea.addEventListener('keydown', event => {
    if (event.key === 'Tab') {
      event.preventDefault();
      const start = textarea.selectionStart, end = textarea.selectionEnd;
      if (event.shiftKey) {
        const lineStart = textarea.value.lastIndexOf('\n', start - 1) + 1;
        const remove = textarea.value.slice(lineStart).match(/^ {1,4}/)?.[0].length || 0;
        if (remove) {
          textarea.setRangeText('', lineStart, lineStart + remove, 'select');
          textarea.setSelectionRange(Math.max(lineStart, start - remove), Math.max(lineStart, end - remove));
        }
      } else {
        textarea.setRangeText('    ', start, end, 'end');
      }
      textarea.dispatchEvent(new Event('input', { bubbles: true }));
    } else if (event.key === 'Enter' && !event.shiftKey && !event.ctrlKey && !event.metaKey) {
      const lineStart = textarea.value.lastIndexOf('\n', textarea.selectionStart - 1) + 1;
      const indent = textarea.value.slice(lineStart, textarea.selectionStart).match(/^\s*/)?.[0] || '';
      const previous = textarea.value.slice(lineStart, textarea.selectionStart).trimEnd();
      const extra = previous.endsWith(':') ? '    ' : '';
      if (indent || extra) {
        event.preventDefault();
        textarea.setRangeText(`\n${indent}${extra}`, textarea.selectionStart, textarea.selectionEnd, 'end');
        textarea.dispatchEvent(new Event('input', { bubbles: true }));
      }
    }
  });

  const syncReadOnly = () => { textarea.readOnly = textarea.disabled; };
  new MutationObserver(syncReadOnly).observe(textarea, { attributes: true, attributeFilter: ['disabled'] });
  expandButton.addEventListener('click', () => {
    const expanded = card.classList.toggle('is-expanded');
    expandButton.setAttribute('aria-expanded', String(expanded));
    expandButton.textContent = expanded ? 'Collapse editor' : 'Expand editor';
    paint(textarea.value);
    if (expanded) textarea.focus();
  });
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && card.classList.contains('is-expanded')) {
      card.classList.remove('is-expanded');
      expandButton.setAttribute('aria-expanded', 'false');
      expandButton.textContent = 'Expand editor';
      expandButton.focus();
    }
  });
  formatButton?.addEventListener('click', async () => {
    if (!textarea.value.trim()) return;
    formatButton.disabled = true;
    formatButton.textContent = 'Formatting…';
    try {
      const response = await fetch('/api/custom-analysis/format', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ source: textarea.value }),
      });
      const result = await response.json().catch(() => ({}));
      if (!response.ok) throw new Error(result.error || 'Python formatting is unavailable.');
      textarea.value = result.source;
      textarea.dispatchEvent(new Event('input', { bubbles: true }));
    } catch (error) {
      window.alert(error.message);
    } finally {
      formatButton.disabled = textarea.disabled;
      formatButton.textContent = 'Format Python';
    }
  });
  new MutationObserver(() => { if (formatButton) formatButton.disabled = textarea.disabled; })
    .observe(textarea, { attributes: true, attributeFilter: ['disabled'] });
  syncReadOnly();
  paint(textarea.value);
  card.classList.add('custom-editor-ready');
})();
