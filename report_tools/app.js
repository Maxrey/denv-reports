{
  const safe = s => String(s).replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);

  // ---- enlarge a plot
  const big = document.querySelector('#big');
  document.addEventListener('click', e => {
    const z = e.target.closest('.zoom');
    if (z) { const i = z.querySelector('img'), b = big.querySelector('img'); b.src = i.src; b.alt = i.alt; big.showModal(); }
    else if (e.target === big || e.target.id === 'shut') big.close();
  });

  // ---- feature table of each mode: search, filter and sort
  for (const box of document.querySelectorAll('.index')) {
    const at = s => box.querySelector(s), ths = box.querySelectorAll('.list th'), KEY = 'denv2-' + box.dataset.mode;
    const rows = JSON.parse(at('.data').textContent).map(r => ({ ...r, fc: r.fc === 'inf' ? Infinity : r.fc }));
    const noted = rows.some(r => r.a), up = r => r.fc > 1;
    let st = { q: '', dir: '', k: 'i', d: 1 };
    try { st = { ...st, ...JSON.parse(sessionStorage.getItem(KEY)) }; } catch {}
    const fc = x => x === Infinity ? '∞' : x === 0 ? '0' : x.toFixed(2);
    const p = x => { if (x >= .001) return x.toFixed(4); const [m, e] = x.toExponential(2).split('e-'); return `${m} × 10<sup>−${e}</sup>`; };
    const sign = r => `<i class="${up(r) ? 'up' : 'down'}" aria-label="${up(r) ? 'higher' : 'lower'}">${up(r) ? '▲' : '▼'}</i>`;
    const hits = r => {
      if (st.dir && (st.dir === 'up') !== up(r)) return false;
      const q = st.q.trim().toLowerCase().replace(',', '.');
      return !q || [r.c, r.n, r.mz.toFixed(4), r.rt.toFixed(2), r.a || ''].some(v => v.toLowerCase().includes(q));
    };
    const table = () => {
      const v = r => st.k === 'a' ? (r.a || '\uffff') : r[st.k];
      const id = st.q.trim().toUpperCase(), top = r => r.c === id || String(r.i) === id; // an exact ID goes first
      const shown = rows.filter(hits).sort((a, b) => top(b) - top(a) || (v(a) < v(b) ? -1 : v(a) > v(b) ? 1 : 0) * st.d);
      at('tbody').innerHTML = shown.map(r => `<tr><td><a href="${safe(r.u)}">${safe(r.c)}</a></td>${noted ? `<td>${safe(r.a || '')}</td>` : ''}<td class="n">${r.rt.toFixed(2)}</td><td class="n">${r.mz.toFixed(4)}</td><td class="n">${sign(r)} ${fc(r.fc)}</td><td class="n">${p(r.p)}</td></tr>`).join('');
      at('.count').textContent = shown.length === rows.length ? `${rows.length} features` : shown.length ? `${shown.length} of ${rows.length} features` : 'No features match. Try a shorter number or clear the filters.';
      for (const th of ths) th.dataset.k === st.k ? th.setAttribute('aria-sort', st.d > 0 ? 'ascending' : 'descending') : th.removeAttribute('aria-sort');
    };
    const all = () => { try { sessionStorage.setItem(KEY, JSON.stringify(st)); } catch {} table(); };
    at('input[type=search]').value = st.q;
    at('input[type=search]').addEventListener('input', e => { st.q = e.target.value; all(); });
    for (const i of box.querySelectorAll('input[type=radio]')) {
      i.checked = i.value === st.dir;
      i.addEventListener('change', () => { st.dir = i.value; all(); });
    }
    for (const th of ths) th.firstElementChild.addEventListener('click', () => { st.d = st.k === th.dataset.k ? -st.d : 1; st.k = th.dataset.k; all(); });
    table();
  }
}
