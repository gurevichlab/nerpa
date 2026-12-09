const assert = require('node:assert/strict');
const { test } = require('node:test');
const initSqlJs = require('../src/build_output/static/sql-wasm-inline.js');
const {
    reportSqlColumns, reportSqlRow, createReportSqlDatabase, queryReportSqlRows,
} = require('../src/build_output/static/sql_filter.js');

const columns = reportSqlColumns(
    [{ key: 'origin' }, { key: 'name' }],
    [{ key: 'accessions' }, { key: 'taxonomy' }, { key: 'prediction_uncertainty' }],
    [['spectrum_id', 'TEXT'], ['ms_score', 'REAL']],
);
const makeRow = (options, ms) => ({
    ...reportSqlRow({ item: { Match_ID: '001', score: 19.9999 }, ...options }), ...ms,
});

test('filters physical rows independently, with raw numeric values and textual metadata', async () => {
    const db = createReportSqlDatabase(await initSqlJs(), columns, [
        makeRow({
            nrpID: 'original', uncertainty: 0.24999,
            nrpMetadata: { origin: "O'Brien" }, bgcMetadata: { taxonomy: ['A', 'B'] },
        }, { spectrum_id: '0003', ms_score: 9.9 }),
        makeRow({ nrpID: 'duplicate', uncertainty: 0.25, nrpMetadata: { name: '' } }),
    ]);
    try {
        assert.deepEqual(queryReportSqlRows(db, "match_id = '001'"), [0, 1]);
        assert.deepEqual(queryReportSqlRows(db, 'nerpa_score >= 20'), []);
        assert.deepEqual(queryReportSqlRows(db, `prediction_uncertainty < 0.25 AND
            (nrp_producer = 'O''Brien' OR nrp_name = 'other') AND taxonomy = 'A; B'`), [0]);
        assert.deepEqual(queryReportSqlRows(db, "spectrum_id = '0003' AND ms_score < 10"), [0]);
        assert.deepEqual(queryReportSqlRows(db, 'nrp_name IS NULL AND spectrum_id IS NULL'), [1]);
        assert.deepEqual(queryReportSqlRows(db, '1 -- trailing comment'), [0, 1]);
        assert.throws(() => queryReportSqlRows(db, 'not_a_field = 1'), /no such column/);
        assert.throws(() => queryReportSqlRows(db, '1); SELECT 1; --'), /one WHERE condition/);
        assert.throws(() => db.run('DELETE FROM matches'), /readonly/);
        assert.deepEqual(queryReportSqlRows(db, '1'), [0, 1]);
    } finally {
        db.close();
    }
});
