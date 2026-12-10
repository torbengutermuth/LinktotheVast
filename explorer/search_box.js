// Search field with suggestions (suggest.py). Streamlit calls this function again with new
// `data` after every rerun of the field's fragment; the elements are made once and kept, so
// typing, focus and the caret survive. Enter searches the typed text at once (or the
// highlighted suggestion): it never waits for suggestions.
//
// Triggers sent to Python: "query" (the typed text, 150 ms after the last key) and
// "submit" ({term, mode}).

const DEBOUNCE_MS = 150;
const MIN_LENGTH = 2;

export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  let root = parentElement.querySelector(".lttv-search");
  if (!root) {
    root = build(parentElement);
  }
  const state = root._state;
  state.send = setTriggerValue;
  const input = root.querySelector("input");

  root.querySelector(".label-text").textContent = data.label || "";
  const help = root.querySelector(".help");
  help.hidden = !data.help;
  help.title = data.help || "";
  input.placeholder = data.placeholder || "";

  // A new submitted term (from this field or set by another page) replaces the text.
  if (state.value !== data.value) {
    state.value = data.value;
    input.value = data.value || "";
    state.items = [];
    state.active = -1;
  }
  root.querySelector(".clear").hidden = !input.value;

  // Suggestions are shown only for the text that is in the field now.
  if (data.query && data.query === input.value.trim()) {
    state.items = data.suggestions || [];
    state.active = -1;
  }
  state.render();
}

function build(parentElement) {
  const root = document.createElement("div");
  root.className = "lttv-search";
  root.innerHTML = `
    <label class="label"><span class="label-text"></span><span class="help" hidden>?</span></label>
    <div class="field">
      <input type="text" autocomplete="off" spellcheck="false" />
      <button class="clear" type="button" title="Clear" hidden>×</button>
    </div>
    <ul class="menu" role="listbox" hidden></ul>`;
  parentElement.appendChild(root);

  const input = root.querySelector("input");
  const menu = root.querySelector(".menu");
  const clear = root.querySelector(".clear");
  const state = { items: [], active: -1, timer: null, value: null, send: null };
  root._state = state;

  const focused = () => root.getRootNode().activeElement === input;

  state.render = () => {
    menu.replaceChildren(
      ...state.items.map((item, i) => {
        const li = document.createElement("li");
        li.dataset.i = String(i);
        li.textContent = item.label;
        li.setAttribute("role", "option");
        if (i === state.active) li.classList.add("active");
        return li;
      }),
    );
    if (state.items.length) {
      const hint = document.createElement("li");
      hint.className = "hint";
      hint.textContent = "Enter searches the typed text · ↑↓ choose a suggestion";
      menu.appendChild(hint);
    }
    menu.hidden = !(state.items.length && focused());
  };

  const submit = (term, mode) => {
    clearTimeout(state.timer);
    state.items = [];
    state.active = -1;
    state.render();
    state.send("submit", { term, mode: mode ?? null });
  };

  input.addEventListener("input", () => {
    clear.hidden = !input.value;
    clearTimeout(state.timer);
    const q = input.value.trim();
    if (q.length < MIN_LENGTH) {
      state.items = [];
      state.render();
      return;
    }
    state.timer = setTimeout(() => state.send("query", q), DEBOUNCE_MS);
  });

  input.addEventListener("keydown", (e) => {
    if (e.key === "ArrowDown" && state.items.length) {
      state.active = Math.min(state.active + 1, state.items.length - 1);
      state.render();
      e.preventDefault();
    } else if (e.key === "ArrowUp" && state.items.length) {
      state.active = Math.max(state.active - 1, -1);
      state.render();
      e.preventDefault();
    } else if (e.key === "Enter") {
      e.preventDefault();
      const item = state.items[state.active];
      if (item) {
        input.value = item.term;
        submit(item.term, item.mode);
      } else {
        submit(input.value.trim(), null);
      }
    } else if (e.key === "Escape") {
      state.items = [];
      state.active = -1;
      state.render();
    }
  });

  input.addEventListener("focus", () => state.render());
  input.addEventListener("blur", () => setTimeout(() => state.render(), 150));

  // mousedown, not click: it comes before the input loses focus.
  menu.addEventListener("mousedown", (e) => {
    const li = e.target.closest("li[data-i]");
    if (!li) return;
    e.preventDefault();
    const item = state.items[Number(li.dataset.i)];
    input.value = item.term;
    submit(item.term, item.mode);
  });

  clear.addEventListener("click", () => {
    input.value = "";
    clear.hidden = true;
    submit("", null);
    input.focus();
  });

  return root;
}
