const firstIndexInput = document.getElementById('firstIndex');
function restoreLinkedFirstIndex() {
  const previous = firstIndexInput.value;
  firstIndexInput.value = new URL(location.href).searchParams.get('firstIndex') ?? firstIndexInput.defaultValue;
  if (!firstIndexInput.validity.valid) firstIndexInput.value = firstIndexInput.defaultValue;
  return firstIndexInput.value !== previous;
}
restoreLinkedFirstIndex();
window.addEventListener('popstate', () => {
  if (restoreLinkedFirstIndex()) firstInputIndexChanged();
});
firstIndexInput.addEventListener('input', firstInputIndexChanged);

const inputElement = document.getElementById('input');
inputElement.addEventListener('input', spaceMainInputChanged);
inputElement.addEventListener('input', transformMainInputChanged);
inputElement.addEventListener('input', handleInputEdited);
// Ctrl+Enter (Cmd+Enter) runs the tools that take milliseconds; the others wait for their button.
inputElement.addEventListener('keydown', event => {
  if (event.key !== 'Enter' || !(event.ctrlKey || event.metaKey)) return;
  event.preventDefault();
  if (!runInstantaneousTool()) {
    const button = document.querySelector('.tab-panel.active .button-primary, .tab-panel.active button.run');
    setStatus(button ? 'Press “' + button.textContent.trim() + '” to run this tool.' : '');
  }
});
// Controls that change what the active tool reads: update the input-use line once their own
// handlers have run.
document.addEventListener('change', updateInputUseNotice);
document.addEventListener('click', event => {
  if (event.target.closest && event.target.closest('.tab-panel button')) updateInputUseNotice();
});
window.addEventListener('hashchange', () => {
  const route = parseRoute(location.hash);
  if (route.workflow !== activeWorkflow) setWorkflow(route.workflow, { skipHash: true, tab: route.tab });
  else if (route.tab !== activeTab) switchTab(route.tab, null, { skipHash: true });
});
installHelpTipLayer();
installTabKeyboard();
installStaleObservers();
updateTransformControls();
const initialRoute = parseRoute(location.hash);
setWorkflow(initialRoute.workflow, { keepInput: true, skipHash: true, tab: initialRoute.tab });
const wasmInitialization = init();
