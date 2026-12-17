const assert = require('node:assert/strict');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { test } = require('node:test');
const vm = require('node:vm');

const interaction = readFileSync(join(__dirname, '../src/build_output/static/interaction.js'), 'utf8');

function svgElement() {
    return {
        attributes: {}, childNodes: [],
        get id() { return this.attributes.id ?? ''; },
        setAttribute(name, value) { this.attributes[name] = value; },
        appendChild(child) { this.childNodes.push(child); },
        addEventListener() {},
    };
}

function drawRows(distribution, matchedResidue, activationOrder = true) {
    const svg = svgElement();
    const module = { a_domain: {}, domains_sequence: ['A'], specificity_distribution: distribution };
    const genes = [{ gene_id: 'gene', coords: {}, modules: [module] }];
    const alignment = [{ Gene: 'gene', 'A-domain_idx': 0, Top_scoring_residues: 'Val',
        NRP_residue: matchedResidue, rBAN_idx: matchedResidue === '---' ? '---' : 1 }];
    const context = vm.createContext({
        bgcModuleIndex: new Map([['bgc', genes]]), data: [], structuredClone,
        specificity_predictions_view_config: { max_events: 4, min_probability: 0.05 },
        document: { getElementById: () => svg, createElementNS: svgElement },
        alignment,
    });
    vm.runInContext(interaction, context);
    vm.runInContext(`${activationOrder ? 'drawModulesAlign' : 'drawModulesBGC'}('bgc', 'nrp', alignment, 'table')`, context);
    const table = svg.childNodes[0].childNodes.find(child => child.attributes.class?.includes('module-distribution-table'));
    return table?.childNodes.filter((_, index) => index % 3 === 1).map((text, index) => [
        text.textContent, table.childNodes[index * 3 + 2].textContent, text.attributes.fill,
    ]);
}

const normal = '#333333';
const red = '#b00000';

test('activation order includes a low-probability match in red with up to three alternatives', () => {
    assert.deepEqual(drawRows({ Pro: 0.01, Gly: 0.24, Asp: 0.2, Val: 0.25, Leu: 0.3 }, 'Pro'), [
        ['Leu', '0.30', normal], ['Val', '0.25', normal], ['Gly', '0.24', normal],
        ['Pro', '0.01', red], ['rest', '0.20', normal],
    ]);
});

test('activation order ranks the matched residue once and keeps rest last even if larger', () => {
    assert.deepEqual(drawRows({ Pro: 0.2, Gly: 0.4, Val: 0.05, Asp: 0.02, Leu: 0.03 }, 'Pro'), [
        ['Gly', '0.40', normal], ['Pro', '0.20', red], ['Val', '0.05', normal], ['rest', '0.05', normal],
    ]);
    assert.deepEqual(drawRows({ Val: 0.05, Asp: 0.04, Leu: 0.04 }, 'Pro'), [
        ['Val', '0.05', normal], ['Pro', '—', red], ['rest', '0.08', normal],
    ]);
});

test('activation order keeps rest at zero and does not highlight skipped modules', () => {
    assert.deepEqual(drawRows({ Val: 1 }, '---'), [
        ['Val', '1.00', normal], ['rest', '0.00', normal],
    ]);
    assert.deepEqual(drawRows({}, 'Pro'), [['Pro', '—', red], ['rest', '—', normal]]);
});

test('genome order keeps the ordinary prediction table without match highlighting', () => {
    assert.deepEqual(drawRows({ Val: 0.1, Pro: 0.05, Gly: 0.3, Leu: 0.55 }, 'Pro', false), [
        ['Leu', '0.55', normal], ['Gly', '0.30', normal], ['Val', '0.10', normal], ['Pro', '0.05', normal],
    ]);
});
