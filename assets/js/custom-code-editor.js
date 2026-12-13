import { basicSetup, EditorView } from 'https://esm.sh/codemirror@6.0.2';
import { python } from 'https://esm.sh/@codemirror/lang-python@6.2.1';
import { HighlightStyle, syntaxHighlighting } from 'https://esm.sh/@codemirror/language@6.11.3';
import { tags } from 'https://esm.sh/@lezer/highlight@1.2.1';
import { Compartment, EditorState } from 'https://esm.sh/@codemirror/state@6.5.2';

const textarea = document.querySelector('#customScriptEditor');
const card = document.querySelector('.custom-editor-card');
const expandButton = document.querySelector('#expandCustomEditor');
const formatButton = document.querySelector('#formatCustomScript');
if (textarea && card && expandButton) {
  try {
    const editorHost = document.createElement('div');
    editorHost.id = 'customCodeMirror';
    textarea.insertAdjacentElement('afterend', editorHost);
    let syncing = false;
    const editableCompartment = new Compartment();
    const pythonHighlight = HighlightStyle.define([
      { tag: tags.keyword, color: 'var(--code-keyword)', fontWeight: '600' },
      { tag: tags.string, color: 'var(--code-string)' },
      { tag: tags.number, color: 'var(--code-number)' },
      { tag: tags.comment, color: 'var(--code-comment)', fontStyle: 'italic' },
      { tag: tags.function(tags.variableName), color: 'var(--code-function)' },
      { tag: tags.definition(tags.variableName), color: 'var(--code-definition)' },
      { tag: tags.typeName, color: 'var(--code-type)' },
      { tag: tags.operator, color: 'var(--code-operator)' },
    ]);
    const editor = new EditorView({
      parent: editorHost,
      state: EditorState.create({
        doc: textarea.value,
        extensions: [
          basicSetup,
          python(),
          EditorView.lineWrapping,
          syntaxHighlighting(pythonHighlight),
          EditorView.theme({
            '&': { color: 'var(--code-ink)', backgroundColor: 'var(--code-bg)', fontSize: '13px' },
            '.cm-content': { fontFamily: 'var(--mono)', padding: '14px 0', caretColor: 'var(--code-ink)' },
            '.cm-gutters': { backgroundColor: 'var(--code-gutter)', color: 'var(--code-muted)', border: '0', borderRight: '1px solid var(--code-border)' },
            '.cm-activeLineGutter, .cm-activeLine': { backgroundColor: 'var(--code-active)' },
            '&.cm-focused': { outline: '2px solid #6d9b72', outlineOffset: '2px' },
            '.cm-selectionBackground': { backgroundColor: 'var(--code-selection) !important' },
          }, { dark: document.documentElement.dataset.theme === 'dark' }),
          EditorView.updateListener.of(update => {
            if (!update.docChanged || syncing) return;
            syncing = true;
            textarea.value = update.state.doc.toString();
            textarea.dispatchEvent(new Event('input', { bubbles: true }));
            syncing = false;
          }),
          editableCompartment.of(EditorView.editable.of(!textarea.disabled)),
        ],
      }),
    });
    editor.contentDOM.setAttribute('aria-label', 'Python source editor');
    editor.contentDOM.setAttribute('aria-describedby', 'customEditorHelp');
    card.classList.add('custom-editor-ready');
    textarea.addEventListener('input', () => {
      if (syncing || editor.state.doc.toString() === textarea.value) return;
      syncing = true;
      editor.dispatch({ changes: { from: 0, to: editor.state.doc.length, insert: textarea.value } });
      syncing = false;
    });
    const syncDisabled = () => editor.dispatch({ effects: editableCompartment.reconfigure(EditorView.editable.of(!textarea.disabled)) });
    new MutationObserver(syncDisabled).observe(textarea, { attributes: true, attributeFilter: ['disabled'] });
    expandButton.addEventListener('click', () => {
      const expanded = card.classList.toggle('is-expanded');
      expandButton.setAttribute('aria-expanded', String(expanded));
      expandButton.textContent = expanded ? 'Collapse editor' : 'Expand editor';
      if (expanded) editor.focus();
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
        editor.dispatch({ changes: { from: 0, to: editor.state.doc.length, insert: result.source } });
        textarea.value = result.source;
        textarea.dispatchEvent(new Event('input', { bubbles: true }));
      } catch (error) {
        window.alert(error.message);
      } finally {
        formatButton.disabled = textarea.disabled;
        formatButton.textContent = 'Format Python';
      }
    });
    new MutationObserver(() => {
      formatButton.disabled = textarea.disabled;
    }).observe(textarea, { attributes: true, attributeFilter: ['disabled'] });
  } catch (error) {
    console.warn('Python editor enhancements could not load; using the plain text editor.', error);
  }
}
