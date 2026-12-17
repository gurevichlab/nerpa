const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { test } = require('node:test');
const vm = require('node:vm');

const reportDir = join(__dirname, '../src/build_output');
const interaction = readFileSync(join(reportDir, 'static/interaction.js'), 'utf8');

function loadReport(template, globals) {
    const html = readFileSync(join(reportDir, template), 'utf8');
    const script = html.match(/<script>([\s\S]*?)<\/script>/)[1]
        .replace('{{MATCH_CLASSIFICATION_CONFIG}}', '{}');
    const elements = new Map();
    function element(id) {
        if (!elements.has(id)) {
            const heading = { firstElementChild: { textContent: id }, querySelector: () => heading.select };
            elements.set(id, {
                style: {}, parentElement: heading, addEventListener() {}, add() {}, setAttribute() {},
                getAttribute() {}, after(select) { heading.select = select; },
            });
        }
        return elements.get(id);
    }
    const context = vm.createContext({
        document: {
            getElementById: element, querySelector: element, addEventListener() {},
            createElement: () => ({ options: [], setAttribute() {}, replaceChildren(...options) { this.options = options; } }),
        },
        Option: class { constructor(text, value) { this.value = value; } },
        window: { addEventListener() {}, removeEventListener() {} },
        nrp_metadata: [], bgc_metadata: [], modules_data: [], bgc_representatives: [], nrp_representatives: [],
        template_free_report: false, candidate_NRPs: {}, spectra_matching_results: [],
        console, ...globals,
    });
    const run = code => vm.runInContext(code, context);
    run(interaction);
    run(script);
    run(`matchList = { selectMatch() {} };
        deselectTable = fillGeneralMatchInfo = toggleAlignmentColumnVisibility = () => {};
        drawModulesAlign = drawModulesBGC = () => {};
        drawMolecule = resizeMol = setResidueLabels = () => {};`);
    return { run, element, clickEye: panel => element(`${panel}Eye`).onclick() };
}

const data = [1, 2].map(idx => ({
    bgc_variant_id: { bgc_id: { antiSMASH_file: `/genome${idx}/data.json`, contig_idx: 1, bgc_idx: 1 } },
    nrp_variant_id: { nrp_id: `nrp${idx}` },
    alignment: [],
}));

test('Nerpa keeps open and closed panels and the selected NRP view across matches', () => {
    const drawn = [];
    const moduleViews = [];
    const { run, element, clickEye } = loadReport('main_report_template.html', { data, drawn, moduleViews, molecule_image: {} });
    run(`drawGraph = id => drawn.push(id);
        drawModulesAlign = (...args) => moduleViews.push('activation:' + args[3]);
        drawModulesBGC = (...args) => moduleViews.push('genome:' + args[3]);
        showMatchViewer('0');`);
    assert.equal(element('alignmentViewerContainer').style.display, 'none');
    assert.equal(element('moduleViewerAlignDiv').style.display, 'block');
    assert.equal(element('moduleViewerBGCDiv').style.display, 'none');
    assert.deepEqual(moduleViews, ['activation:table']);
    clickEye('moduleBGC');
    assert.deepEqual(moduleViews, ['activation:table', 'genome:table']);
    clickEye('alignment');
    clickEye('genome');
    clickEye('match');
    clickEye('moduleAlign');
    clickEye('module');
    const nrpView = element('nrpEye').parentElement.select;
    nrpView.value = 'Without residue labels';
    nrpView.onchange();
    clickEye('nrp');

    run(`showMatchViewer('1');`);
    for (const id of ['matchViewerContainer', 'moduleViewerContainer', 'moduleViewerAlignDiv', 'nrpViewerContainer']) {
        assert.equal(element(id).style.display, 'none', id);
    }
    assert.equal(element('alignmentViewerContainer').style.display, 'block');
    assert.equal(element('genomeViewer').style.display, 'block');
    assert.match(element('genomeViewer').src, /genome2/);
    assert.deepEqual(drawn, ['nrp1', 'nrp2']);
    clickEye('module');
    assert.equal(element('moduleViewerAlignDiv').style.display, 'none');
    assert.equal(element('moduleViewerBGCDiv').style.display, 'block');
    clickEye('nrp');
    assert.equal(nrpView.value, 'Without residue labels');
});

test('Nerpa shows P-value after Score for representative and duplicate rows', () => {
    const { run } = loadReport('main_report_template.html', { data, reportSqlRow: () => ({}) });
    const scoreIndex = run(`mainColumns.findIndex(col => col.header === 'Score')`);
    assert.equal(run(`mainColumns[${scoreIndex + 1}].header`), 'P-value');
    assert.equal(run(`mainColumns[${scoreIndex + 1}].hidden`), false);

    run(`document.createElement = () => ({ dataset: {}, classList: { add() {} }, insertAdjacentHTML() {} });
        appendMetadataCells = () => {};
        const renderRow = (pValue, isRepresentative) => buildMainTableRow({
            item: { Match_ID: '000', score: 20, p_value: pValue },
            nrp_id: 'nrp1', bgc_id: data[0].bgc_variant_id.bgc_id, bgc_variant_idx: 0, isRepresentative,
        }).innerHTML;`);
    for (const isRepresentative of [true, false]) {
        for (const [value, expected] of [['0.0000001234', '1.23e-7'], ['0', '0.00'], ['null', 'n/a']]) {
            const cells = [...run(`renderRow(${value}, ${isRepresentative})`).matchAll(/<td[^>]*>(.*?)<\/td>/g)];
            assert.equal(cells[scoreIndex + 1][1], expected);
        }
    }
});

test('Nerpa-MS restores the diff preference after a match without a diff', () => {
    const drawn = [];
    const { run, element, clickEye } = loadReport('ms_report_template.html', {
        data, drawn, candidate_alignments: {}, molecule_image_variants: {}, monomer_graph: { nrp1: {} },
    });
    run(`dataExpand.push(
            { matchID: 0, variantID: 'a' },
            { matchID: 1, variantID: 'b', templateFree: true },
            { matchID: 0, variantID: 'c' },
        );
        renderAlignmentTable = () => {};
        clearCandidateDrawings = drawVariantGraph = drawSpectrum = resizeSpectrum = () => {};
        getVariantObject = () => ({ old_to_new_mon_map: [] });
        drawCandidateNRP = id => drawn.push(id);
        drawCandidateDiff = (_, id) => drawn.push(id);
        showMatchViewer('0');`);
    clickEye('diff');
    clickEye('candidate');
    clickEye('nrp');
    run(`showMatchViewer('1');`);
    assert.equal(element('diffEye').parentElement.hidden, true);
    assert.equal(element('graphModContainer').style.display, 'none');
    run(`showMatchViewer('2');`);
    assert.equal(element('diffEye').parentElement.hidden, false);
    assert.equal(element('graphModContainer').style.display, 'block');
    assert.equal(element('candidateNRPContainer').style.display, 'none');
    assert.equal(element('nrpViewerContainer').style.display, 'none');
    assert.deepEqual(drawn, ['a', 'a', 'c']);
    clickEye('candidate');
    assert.deepEqual(drawn, ['a', 'a', 'c', 'c']);
});

test('Nerpa-MS exposes MGF columns and renders retention time in the spectrum detail', () => {
    const { run, element } = loadReport('ms_report_template.html', {
        data,
        spectra: {
            measured: { peaks: [], precursor_mass: 456.78912, retention_time_seconds: 0 },
            missing: { peaks: [], precursor_mass: null, retention_time_seconds: null },
        },
        ChemDoodle: {
            PerspectiveCanvas: class { styles = {}; loadSpectrum() {} },
            readJCAMP() {},
        },
    });
    for (const header of ['Precursor Mass (m/z)', 'Retention Time (s)']) {
        assert.equal(run(`mainColumns.find(col => col.header === ${JSON.stringify(header)}).hidden`), true);
    }
    element('spectrum').getBoundingClientRect = () => ({ width: 200, height: 100 });
    element('spectrumSvg').childNodes = [];
    run(readFileSync(join(reportDir, 'static/interaction_ms.js'), 'utf8'));
    run(`peakArrayToJcamp = colorMatchedPeaks = initPeakTable = () => {};
        getSpectrumVariantMatch = () => ({ score: 42 });
        drawSpectrum('measured', 'variant');`);
    assert.match(element('spectrumInfo').innerHTML, /Precursor \(m\/z\):<\/strong> 456\.789/);
    assert.match(element('spectrumInfo').innerHTML, /Retention Time \(s\):<\/strong> 0\.000/);
    run(`drawSpectrum('missing', 'variant');`);
    assert.match(element('spectrumInfo').innerHTML, /Retention Time \(s\):<\/strong> n\/a/);
});