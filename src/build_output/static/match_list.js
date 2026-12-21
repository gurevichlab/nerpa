// The original rows stay in the match table, so only that table can open details.
function createMatchList({
    table, defaultSortColumn, resetMatchViewer, openMatch, onGroupChange, onMatchChange,
    groupMatchID = row => row.dataset.matchId, includeJoinedRows = false,
}) {
    const body = table.tBodies[0];
    const view = document.getElementById('matchListView');
    const groups = document.getElementById('matchGroupTable');
    const groupBody = groups.tBodies[0];
    const groupContainer = groups.parentElement;
    const groupSection = document.getElementById('matchGroupSection');
    const groupHelp = document.getElementById('matchGroupHelp');
    const matchContainer = table.parentElement;
    const headers = Array.from(table.tHead.rows[0].cells);
    groups.tHead.replaceChildren(table.tHead.rows[0].cloneNode(true));
    const groupHeaders = Array.from(groups.tHead.rows[0].cells);
    const rows = Array.from(body.rows);
    let eligible = new Set();
    let groupKey;
    let renderedMode;
    let renderedGroupKey;
    let groupRows = []; // Eligible rows in the current view, before applying Match IDs.
    let groupMatchIDs = new Set();
    let selectedMatch;
    let matchesCollapsed = false;
    let sortColumn = defaultSortColumn;
    let sortDirection = 'desc';

    function alignColumns() {
        const scrollLeft = groupContainer.scrollLeft;
        // Measure each table in its normal automatic layout before sharing widths.
        for (const [listTable, columns] of [[groups, groupHeaders], [table, headers]]) {
            listTable.classList.remove('aligned-match-columns');
            listTable.style.removeProperty('width');
            for (const column of columns) column.style.removeProperty('width');
        }
        if (view.value === 'joined' || matchContainer.hidden) return;

        const upperWidths = groupHeaders.map(cell => cell.getBoundingClientRect().width);
        const lowerWidths = headers.map(cell => cell.getBoundingClientRect().width);
        const widths = upperWidths.map((width, index) => Math.max(width, lowerWidths[index]));
        if (!widths.some(Boolean)) return;
        const borderWidth = groups.getBoundingClientRect().width - upperWidths.reduce((a, b) => a + b, 0);
        const tableWidth = widths.reduce((a, b) => a + b, borderWidth);
        for (const [listTable, columns] of [[groups, groupHeaders], [table, headers]]) {
            listTable.classList.add('aligned-match-columns');
            listTable.style.width = `${tableWidth}px`;
            columns.forEach((column, index) => {
                if (widths[index]) column.style.width = `${widths[index]}px`;
            });
        }
        groupContainer.scrollLeft = scrollLeft;
        matchContainer.scrollLeft = groupContainer.scrollLeft;
    }

    // The sum of the column maxima can be wider than the available space.
    groupContainer.addEventListener('scroll', () => {
        if (!matchContainer.hidden) matchContainer.scrollLeft = groupContainer.scrollLeft;
    });
    matchContainer.addEventListener('scroll', () => {
        if (view.value !== 'joined' && !matchContainer.hidden) groupContainer.scrollLeft = matchContainer.scrollLeft;
    });
    window.addEventListener('resize', alignColumns);
    // The checkbox's own handler updates both tables before this event bubbles up.
    document.getElementById('mainCheckboxContainer').addEventListener('change', alignColumns);

    function setMatchesCollapsed(collapsed) {
        matchesCollapsed = collapsed;
        updateMatchVisibility();
        alignColumns();
    }

    function updateMatchVisibility() {
        const grouped = view.value !== 'joined';
        const hasGroup = grouped && groupKey !== undefined;
        matchContainer.hidden = grouped && (!hasGroup || matchesCollapsed);
        if (hasGroup) {
            setPanelVisibility('groupMatches', matchesCollapsed,
                () => setMatchesCollapsed(false), () => setMatchesCollapsed(true));
        } else {
            setPanelView('groupMatches');
        }
    }

    function applyGroupMatchFilter() {
        for (const row of groupRows) {
            row.hidden = groupMatchIDs.size > 0 && !groupMatchIDs.has(groupMatchID(row));
        }
        if ((view.value !== 'joined' || includeJoinedRows) && selectedMatch?.hidden) resetMatchViewer();
    }

    function render() {
        const mode = view.value;
        const grouped = mode !== 'joined';
        groupSection.hidden = !grouped;
        const topRows = new Map();
        if (grouped) {
            for (const row of rows) {
                if (eligible.has(row) && !topRows.has(row.dataset[mode])) {
                    topRows.set(row.dataset[mode], row);
                }
            }
            if (!topRows.has(groupKey)) groupKey = undefined;
        }

        updateMatchVisibility();
        matchContainer.classList.toggle('grouped-match-container', grouped);
        table.classList.toggle('grouped-matches', grouped);
        // An ID list entered before picking a group applies to the first group picked.
        const groupChanged = mode !== renderedMode
            || (renderedGroupKey !== undefined && groupKey !== renderedGroupKey);
        renderedMode = mode;
        renderedGroupKey = groupKey;
        if (groupChanged) groupMatchIDs.clear();
        groupRows = [];
        for (const row of rows) {
            row.hidden = !eligible.has(row) || (grouped && row.dataset[mode] !== groupKey);
            if ((grouped || includeJoinedRows) && !row.hidden) groupRows.push(row);
        }
        applyGroupMatchFilter();
        // topRows holds the original row shown at the top of each group's table.
        onGroupChange?.({
            rows: groupRows, matchIDs: groupMatchIDs, joined: !grouped,
            topRows: [...topRows.values()],
        });

        groupBody.replaceChildren();
        if (!grouped) {
            alignColumns();
            return;
        }
        const entity = { bgc: 'BGC', nrp: 'NRP', nerpaMatch: 'Nerpa match' }[mode];
        groupHelp.textContent = topRows.size
            ? `Click a row to select the top match for that ${entity}.`
            : `No ${entity} groups match the current filters.`;
        for (const [key, row] of topRows) {
            const summary = row.cloneNode(true);
            summary.hidden = false;
            summary.removeAttribute('style');
            summary.tabIndex = 0;
            summary.classList.remove('selected-match');
            summary.classList.toggle('selected-group', key === groupKey);
            // Keep summary cells inert; activation selects the corresponding original row.
            for (const cell of summary.cells) {
                cell.style.removeProperty('border');
                cell.style.removeProperty('background');
                for (const link of cell.querySelectorAll('a')) link.replaceWith(link.textContent);
            }
            function selectGroup() {
                if (groupKey !== key) {
                    if (groupKey !== undefined) resetMatchViewer();
                    groupKey = key;
                    render();
                    groupBody.querySelector('.selected-group').focus({ preventScroll: true });
                }
                matchContainer.scrollTop = 0;
                // Don't open a summary match excluded by the group-table filter.
                if (row.hidden) return;
                if (row.dataset.matchId !== undefined) openMatch(row.dataset.matchId);
                else if (selectedMatch) resetMatchViewer();
            }
            summary.addEventListener('click', selectGroup);
            summary.addEventListener('keydown', event => {
                if (event.key !== 'Enter' && event.key !== ' ') return;
                event.preventDefault();
                selectGroup();
            });
            groupBody.appendChild(summary);
        }
        alignColumns();
    }

    function sortRows() {
        [headers, groupHeaders].forEach(headerList => {
            headerList.forEach((header, index) => {
                header.dataset.sortDirection = index === sortColumn ? sortDirection : '';
            });
        });
        const direction = sortDirection === 'asc' ? 1 : -1;
        const values = new Map(rows.map(row => [row, row.cells[sortColumn].textContent.trim()]));
        const isNumeric = value => value !== '' && Number.isFinite(Number(value));
        rows.sort((a, b) => {
            const x = values.get(a);
            const y = values.get(b);
            return direction * (isNumeric(x) && isNumeric(y) ? Number(x) - Number(y) : x.localeCompare(y));
        });
        const sorted = document.createDocumentFragment();
        for (const row of rows) sorted.appendChild(row);
        body.appendChild(sorted);
    }

    for (const headerList of [headers, groupHeaders]) {
        headerList.forEach((header, index) => header.addEventListener('click', () => {
            sortDirection = sortColumn === index && sortDirection === 'asc' ? 'desc' : 'asc';
            sortColumn = index;
            sortRows();
            render();
        }));
    }
    sortRows();
    body.addEventListener('click', event => {
        if ((view.value === 'joined' && !includeJoinedRows) || event.target.closest('a')) return;
        const row = event.target.closest('tr');
        const id = row && groupMatchID(row);
        if (id != null && !row.hidden) openMatch(id, { groupRow: row });
    });
    view.addEventListener('change', () => {
        groupKey = selectedMatch?.dataset[view.value];
        render();
    });

    return {
        filter(visibleRows) {
            eligible = new Set(visibleRows);
            render();
        },
        setGroupMatchIDs(ids, { reveal = false } = {}) {
            groupMatchIDs = new Set(ids);
            applyGroupMatchFilter();
            if (reveal) {
                matchesCollapsed = false;
                updateMatchVisibility();
                matchContainer.scrollTop = 0;
            }
            alignColumns();
        },
        selectMatch(matchID, { groupRow } = {}) {
            const id = String(matchID);
            selectedMatch = groupRow && groupRows.includes(groupRow) && groupMatchID(groupRow) === id
                ? groupRow : rows.find(row => row.dataset.matchId === id);
            if (!eligible.has(selectedMatch)) {
                selectedMatch = undefined;
            } else if (view.value !== 'joined' && groupKey !== selectedMatch.dataset[view.value]) {
                groupKey = selectedMatch.dataset[view.value];
                render();
            }
            onMatchChange?.(selectedMatch && groupMatchID(selectedMatch));
            return selectedMatch;
        },
        clearMatch() {
            selectedMatch = undefined;
            onMatchChange?.();
        },
    };
}
