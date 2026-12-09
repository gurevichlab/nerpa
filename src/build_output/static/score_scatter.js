// The plot uses eligible rows in the current view, before the ID filter.
function createScoreScatter({ getMatch, openMatch, setMatchIDs }) {
    const chart = document.getElementById('scoreScatter');
    const container = document.getElementById('scoreScatterContainer');
    const message = document.getElementById('scoreScatterMessage');
    const input = document.getElementById('groupMatchIDs');
    const clear = document.getElementById('clearGroupMatchIDs');
    let dots = [];
    let selectedID;
    let filteredIDs = new Set();

    function setPlotHidden(hidden) {
        container.hidden = hidden;
        setPanelVisibility('scoreScatter', hidden, () => setPlotHidden(false), () => setPlotHidden(true));
    }
    setPlotHidden(false);

    function updateDots() {
        for (const { node, matches } of dots) {
            const selected = matches.has(selectedID);
            const filtered = filteredIDs.size === matches.size && [...filteredIDs].every(id => matches.has(id));
            node.classList.toggle('selected', selected);
            node.classList.toggle('filtered', filtered);
            node.setAttribute('aria-pressed', String(selected || filtered));
        }
    }

    function applyFilter(reveal = false) {
        filteredIDs = new Set(input.value.split(',').map(id => id.trim()).filter(Boolean));
        clear.disabled = !input.value;
        setMatchIDs(filteredIDs, { reveal });
        updateDots();
    }

    input.addEventListener('input', () => applyFilter(true));
    clear.addEventListener('click', () => {
        input.value = '';
        input.focus();
        applyFilter();
    });

    function svg(parent, tag, attributes, text) {
        const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
        for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, value);
        if (text !== undefined) node.textContent = text;
        parent.append(node);
        return node;
    }

    function coordinate(value) {
        return (typeof value === 'number' || (typeof value === 'string' && value.trim())) ? Number(value) : NaN;
    }

    function axis(points, key, start, end) {
        let min = Infinity, max = -Infinity;
        for (const point of points) {
            min = Math.min(min, point[key]);
            max = Math.max(max, point[key]);
        }
        const pad = (max - min) * 0.05 || Math.max(Math.abs(min) * 0.05, 0.5);
        min -= pad;
        max += pad;
        return {
            position: value => start + (value - min) / (max - min) * (end - start),
            ticks: Array.from({ length: 5 }, (_, i) => min + i / 4 * (max - min)),
        };
    }

    return {
        selectMatch(id) {
            selectedID = id;
            updateDots();
        },
        render({ rows, matchIDs, joined }) {
            filteredIDs = matchIDs;
            if (!matchIDs.size) input.value = '';
            clear.disabled = !input.value;
            dots = [];
            chart.replaceChildren();
            const points = new Map();
            for (const row of rows) {
                const { scoreNerpaMS, scoreMS } = getMatch(row);
                const x = coordinate(scoreNerpaMS), y = coordinate(scoreMS);
                if (!Number.isFinite(x) || !Number.isFinite(y)) continue;
                const key = `${x},${y}`;
                if (!points.has(key)) points.set(key, { x, y, matches: new Map() });
                const id = row.dataset.expandedMatchId;
                const { matches } = points.get(key);
                // Duplicate BGC/NRP rows share the same expanded match ID.
                if (!matches.has(id) || row.dataset.matchId !== undefined) matches.set(id, row);
            }
            message.textContent = !rows.length && !joined ? 'Select a BGC, NRP, or Nerpa match group to plot its scores.'
                : !points.size ? 'No matches with both scores in this view.'
                : 'Click a dot to open a match. A numbered dot filters the match table to those matches.';
            chart.parentElement.hidden = !points.size;
            if (!points.size) return;

            const left = 94, right = 660, top = 20, bottom = 220;
            const xAxis = axis(points.values(), 'x', left, right);
            const yAxis = axis(points.values(), 'y', bottom, top);
            const tickLabel = value => String(Number(value.toPrecision(6)));
            for (const value of xAxis.ticks) {
                const x = xAxis.position(value);
                svg(chart, 'line', { x1: x, x2: x, y1: top, y2: bottom });
                svg(chart, 'text', { x, y: bottom + 20, 'text-anchor': 'middle' }, tickLabel(value));
            }
            for (const value of yAxis.ticks) {
                const y = yAxis.position(value);
                svg(chart, 'line', { x1: left, x2: right, y1: y, y2: y });
                svg(chart, 'text', { x: left - 7, y, dy: '0.33em', 'text-anchor': 'end' }, tickLabel(value));
            }
            svg(chart, 'path', { d: `M ${left} ${top} V ${bottom} H ${right}`, class: 'score-axis' });
            svg(chart, 'text', { x: (left + right) / 2, y: 264, 'text-anchor': 'middle' }, 'BGC score (Nerpa-MS Score)');
            svg(chart, 'text', { transform: `translate(17 ${(top + bottom) / 2}) rotate(-90)`, 'text-anchor': 'middle' }, 'MS score');

            for (const { x, y, matches } of points.values()) {
                const count = matches.size;
                const label = `BGC score: ${x}; MS score: ${y}; ${count === 1 ? `match ${matches.keys().next().value}` : `${count} matches`}`;
                const node = svg(chart, 'g', {
                    transform: `translate(${xAxis.position(x)} ${yAxis.position(y)})`,
                    class: 'score-dot', tabindex: 0, role: 'button', 'aria-label': label,
                });
                svg(node, 'title', {}, label);
                svg(node, 'circle', { r: count === 1 ? 6 : 10 + 3 * String(count).length });
                if (count > 1) svg(node, 'text', { 'text-anchor': 'middle', dy: '0.33em' }, count);
                dots.push({ node, matches });
                function activate() {
                    if (count === 1) {
                        const [[id, row]] = matches;
                        if (filteredIDs.size && !filteredIDs.has(id)) {
                            input.value = '';
                            applyFilter();
                        }
                        openMatch(id, { groupRow: row });
                    } else {
                        const wasFiltered = node.classList.contains('filtered');
                        input.value = wasFiltered ? '' : [...matches.keys()].join(', ');
                        applyFilter(!wasFiltered);
                    }
                }
                node.addEventListener('click', activate);
                node.addEventListener('keydown', event => {
                    if (event.key !== 'Enter' && event.key !== ' ') return;
                    event.preventDefault();
                    if (!event.repeat) activate();
                });
            }
            updateDots();
        },
    };
}
