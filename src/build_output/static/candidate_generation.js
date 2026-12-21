// "Matching against mass spectra" panel of the Nerpa report.
//
// The report is a static file, so it can't run anything itself. Instead it builds
// a ready-to-paste nerpa_ms.py command for the matches shown in the match table,
// with the matches table embedded as a heredoc. Finished runs are listed from
// candidate_generation/runs_index.js, which nerpa_ms.py rewrites after each run.
//
// Expects from the report: `candidateGenerationConfig` (embedded by html_reporter.py),
// `matchClassifications`, `filteredMatchRows` and `matchListView`.

window.candidateGeneration = (() => {
    const MAX_MATCH_IDS_PART_LENGTH = 40;
    const MAX_SPECTRA_PART_LENGTH = 40;
    const SPECTRA_PATH_STORAGE_KEY = 'nerpaCandidateGenerationSpectraPath';
    const MODE_COMMENT_PREFIX = '# mode: ';
    const TSV_COLUMNS = [
        'nerpa_match_id', 'mode', 'max_edits',
        'num_generated_candidates_per_num_edits', 'num_generated_candidates_per_scaffold',
    ];
    const PARAMETER_LABELS = {
        mode: 'Mode',
        max_edits: 'Max edits',
        num_generated_candidates_per_num_edits: 'Candidates per edit count',
        num_generated_candidates_per_scaffold: 'Candidates per scaffold',
        num_matches: 'Number of matches',
    };

    const element = id => document.getElementById(id);

    function readForm() {
        return {
            mode: element('cgMode').value,
            spectraPath: element('cgSpectraPath').value.trim(),
            kakapoMode: element('cgKakapoMode').value,
            maxEdits: element('cgMaxEdits').value,
            perNumEdits: element('cgPerNumEdits').value,
            perScaffold: element('cgPerScaffold').value,
            runName: element('cgRunName').value.trim(),
        };
    }

    // ---------- which matches, in which mode ----------

    // Grouped views show one match per group in the top table; those are the ones used.
    // The joined view has a single table, so every row passing the filters is used.
    function displayedMatchRows() {
        const view = window.matchListView;
        if (view && !view.joined) return view.topRows || [];
        return window.filteredMatchRows || [];
    }

    function displayedMatches() {
        return displayedMatchRows()
            // Duplicate (non-representative) rows have no match ID; they repeat another match.
            .filter(row => row.dataset.matchId !== undefined)
            .map(row => ({
                id: parseInt(row.dataset.matchId, 10),
                classification: row.dataset.matchClassification,
            }))
            .sort((first, second) => first.id - second.id);
    }

    // The `auto` strategy: de novo for unrelated matches, template-based for product variants,
    // and skip the rest.
    function resolveMode(mode, classification) {
        if (mode !== 'auto') return mode;
        if (classification === matchClassifications.variant) return 'template-based';
        if (classification === matchClassifications.unrelated) return 'de-novo';
        return null;
    }

    function buildTsvRows(form) {
        return displayedMatches()
            .map(({ id, classification }) => ({ id, mode: resolveMode(form.mode, classification) }))
            .filter(row => row.mode !== null)
            .map(({ id, mode }) => mode === 'template-based'
                ? [id, mode, form.maxEdits, form.perNumEdits, '']
                : [id, mode, '', '', form.perScaffold]);
    }

    // The mode goes in as a comment because an auto run has rows of both modes,
    // so the run report could not tell afterwards that auto was chosen.
    function buildTsv(form, rows) {
        return [
            MODE_COMMENT_PREFIX + form.mode,
            ...[TSV_COLUMNS, ...rows].map(row => row.join('\t')),
        ].join('\n');
    }

    // ---------- default run name (same rules as candidate_generation_runs.py) ----------

    function compressMatchIds(ids) {
        const ranges = [];
        for (const id of [...new Set(ids)].sort((first, second) => first - second)) {
            const last = ranges[ranges.length - 1];
            if (last && id === last[1] + 1) last[1] = id;
            else ranges.push([id, id]);
        }
        return ranges.map(([first, last]) => first === last ? `${first}` : `${first}-${last}`).join('_');
    }

    const makeFilenameSafe = text => text.replace(/[^A-Za-z0-9._-]/g, '_');
    const truncate = (text, maxLength) =>
        text.length <= maxLength ? text : text.slice(0, maxLength - 1) + '+';

    function spectraName(spectraPath) {
        const lastPart = spectraPath.replace(/\/+$/, '').split('/').pop() || 'spectra';
        return lastPart.replace(/\.mgf$/i, '');
    }

    function defaultRunName(form, rows) {
        const matchIdsPart = truncate(compressMatchIds(rows.map(row => row[0])), MAX_MATCH_IDS_PART_LENGTH);
        const spectraPart = truncate(makeFilenameSafe(spectraName(form.spectraPath)), MAX_SPECTRA_PART_LENGTH);
        return [matchIdsPart, form.mode, spectraPart].join('___');
    }

    // ---------- the command ----------

    const shellQuote = text => `'${text.replace(/'/g, `'\\''`)}'`;

    function nerpaResultsDir() {
        // Prefer the report's own location, so a moved results folder still works.
        if (location.protocol === 'file:') {
            return decodeURIComponent(location.pathname).replace(/\/[^/]*$/, '');
        }
        return candidateGenerationConfig.nerpa_results_dir;
    }

    function buildCommand(form, tsv) {
        const root = candidateGenerationConfig.nerpa_root;
        return [
            `${shellQuote(root + '/envs/nerpa/bin/python')} ${shellQuote(root + '/nerpa_ms.py')} \\`,
            `    --nerpa-results ${shellQuote(nerpaResultsDir())} \\`,
            `    --spectra ${shellQuote(form.spectraPath)} \\`,
            `    --run-name ${shellQuote(form.runName)} \\`,
            `    --kakapo-mode ${form.kakapoMode} \\`,
            `    --candidates-tsv <(cat <<'EOF'`,
            tsv,
            'EOF',
            ')',
        ].join('\n');
    }

    // ---------- the new run form ----------

    function updateSummaryAndRunName() {
        const form = readForm();
        const rows = buildTsvRows(form);
        const skipped = displayedMatches().length - rows.length;
        element('cgSummary').textContent =
            `${rows.length} match(es) selected` + (skipped ? `, ${skipped} skipped by the auto strategy` : '');

        const runNameInput = element('cgRunName');
        if (runNameInput.dataset.userEdited !== 'true') runNameInput.value = defaultRunName(form, rows);
    }

    function showCommand() {
        updateSummaryAndRunName();
        const form = readForm();
        const rows = buildTsvRows(form);
        const problem = !rows.length ? 'No matches selected.'
            : !form.spectraPath ? 'Please enter the spectra path.'
            : !form.runName ? 'Please enter a run name.'
            : null;
        element('cgStatus').textContent = problem || '';
        element('cgCommand').value = problem ? '' : buildCommand(form, buildTsv(form, rows));
    }

    async function copyCommand() {
        const commandBox = element('cgCommand');
        try {
            await navigator.clipboard.writeText(commandBox.value);
        } catch {
            commandBox.select();
            document.execCommand('copy');
        }
        element('cgStatus').textContent = 'Copied. Paste it into a bash/zsh terminal.';
    }

    // ---------- the list of finished runs ----------

    // Reuses the report's shared eye-button machinery, so dynamic run panels
    // look and behave like the static ones.
    function setupPanelToggle(panelName, content, initiallyHidden) {
        function setHidden(hidden) {
            content.hidden = hidden;
            setPanelVisibility(panelName, hidden, () => setHidden(false), () => setHidden(true));
        }
        setHidden(initiallyHidden);
    }

    function runParameterRows(run) {
        const parameters = run.parameters || {};
        const shown = Object.entries(PARAMETER_LABELS)
            .filter(([key]) => parameters[key] !== undefined)
            .map(([key, label]) => [label, parameters[key]]);
        return [
            ['Started at', run.started_at],
            ['Spectra', run.spectra],
            ['Kakapo mode', run.kakapo_mode],
            ...shown,
        ];
    }

    function buildParameterTable(run) {
        const table = document.createElement('table');
        for (const [label, value] of runParameterRows(run)) {
            const row = table.insertRow();
            row.insertCell().textContent = label;
            const valueCell = row.insertCell();
            valueCell.textContent = value === null || value === undefined ? 'n/a' : value;
            valueCell.style.paddingLeft = '12px';
        }
        return table;
    }

    function buildRunEntry(run, index) {
        const entry = document.createElement('div');
        const heading = document.createElement('h4');
        heading.className = 'panel-title';
        const title = document.createElement('span');
        const reportLink = document.createElement('a');
        reportLink.href = run.report_path;
        reportLink.textContent = run.run_name;
        title.append(reportLink);
        const eye = document.createElement('button');
        eye.type = 'button';
        eye.className = 'panel-eye';
        eye.id = `cgRun${index}Eye`;
        eye.setAttribute('aria-controls', `cgRun${index}Panel`);
        eye.textContent = '\u{1F441}';
        heading.append(title, ' ', eye);

        const details = document.createElement('div');
        details.id = `cgRun${index}Panel`;
        const tsvHeading = document.createElement('h5');
        tsvHeading.textContent = 'Matches table';
        const tsvBox = document.createElement('pre');
        tsvBox.textContent = run.candidates_tsv || 'n/a';
        tsvBox.style.overflowX = 'auto';
        details.append(buildParameterTable(run), tsvHeading, tsvBox);

        entry.append(heading, details);
        return { entry, details, panelName: `cgRun${index}` };
    }

    function renderRunsList() {
        const runs = window.candidate_generation_runs || [];
        const list = element('cgRunsList');
        list.replaceChildren();
        if (!runs.length) {
            list.textContent = 'No finished runs yet.';
            return;
        }
        const entries = runs.map((run, index) => buildRunEntry(run, index));
        list.append(...entries.map(({ entry }) => entry));
        // The toggles need the elements to be in the document already.
        for (const { details, panelName } of entries) setupPanelToggle(panelName, details, true);
    }

    // ---------- setup ----------

    function fillDefaults() {
        const defaults = candidateGenerationConfig.defaults;
        element('cgMaxEdits').value = defaults.max_edits;
        element('cgPerNumEdits').value = defaults.num_generated_candidates_per_num_edits;
        element('cgPerScaffold').value = defaults.num_generated_candidates_per_scaffold;
        element('cgKakapoMode').value = defaults.kakapo_mode;
        element('cgSpectraPath').value = localStorage.getItem(SPECTRA_PATH_STORAGE_KEY) || '';
    }

    function init() {
        fillDefaults();
        for (const id of ['cgMode', 'cgSpectraPath', 'cgMaxEdits', 'cgPerNumEdits', 'cgPerScaffold']) {
            element(id).addEventListener('input', updateSummaryAndRunName);
        }
        element('cgSpectraPath').addEventListener('change', event =>
            localStorage.setItem(SPECTRA_PATH_STORAGE_KEY, event.target.value.trim()));
        element('cgRunName').addEventListener('input', event => {
            event.target.dataset.userEdited = 'true';
        });
        element('cgResetRunName').addEventListener('click', () => {
            element('cgRunName').dataset.userEdited = 'false';
            updateSummaryAndRunName();
        });
        element('cgBuildCommand').addEventListener('click', showCommand);
        element('cgCopyCommand').addEventListener('click', copyCommand);
        setupPanelToggle('cgNewRun', element('cgNewRunPanel'), true);
        setupPanelToggle('cgAdvanced', element('cgAdvancedPanel'), true);
        updateSummaryAndRunName();
        renderRunsList();
    }

    return { init, onMatchRowsChange: updateSummaryAndRunName };
})();

window.candidateGeneration.init();
