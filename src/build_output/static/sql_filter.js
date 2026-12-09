// sql.js supplies the parser and evaluator. The report still controls row order and visibility.
function reportSqlColumns(nrpColumns, bgcColumns, extraColumns) {
    const metadataColumns = (columns, prefix = '') => columns.map(({ key }) => [
        prefix + (key === 'origin' ? 'producer' : key),
        key === 'prediction_uncertainty' ? 'REAL' : 'TEXT',
    ]);
    return [
        ['match_id', 'TEXT'], ['nerpa_score', 'REAL'], ['nrp_id', 'TEXT'],
        ['genome', 'TEXT'], ['bgc_id', 'TEXT'],
        ...metadataColumns(nrpColumns, 'nrp_'),
        ...metadataColumns(bgcColumns),
        ...extraColumns,
    ];
}

function reportSqlRow({ item, nrpID, bgcID, genome, nrpMetadata, bgcMetadata, uncertainty }) {
    return {
        match_id: item.Match_ID, nerpa_score: item.score, nrp_id: nrpID,
        genome, bgc_id: bgcID,
        ...Object.fromEntries(Object.entries(nrpMetadata ?? {}).map(([key, value]) => [
            `nrp_${key === 'origin' ? 'producer' : key}`, value,
        ])),
        ...bgcMetadata,
        prediction_uncertainty: uncertainty,
    };
}

function reportSqlValue(value, type) {
    if (value == null || value === '') return null;
    if (type === 'TEXT') return Array.isArray(value) ? value.join('; ') : String(value);
    if (typeof value !== 'number' && (typeof value !== 'string' || !value.trim())) return null;
    const number = Number(value);
    return (type === 'INTEGER' ? Number.isSafeInteger(number) : Number.isFinite(number)) ? number : null;
}

function createReportSqlDatabase(SQL, columns, rows) {
    const db = new SQL.Database();
    try {
        db.run(`CREATE TABLE matches (_report_row INTEGER PRIMARY KEY, ${columns.map(([name, type]) => `${name} ${type}`).join(', ')})`);
        db.run('BEGIN');
        const insert = db.prepare(`INSERT INTO matches VALUES (${Array(columns.length + 1).fill('?').join(', ')})`);
        try {
            rows.forEach((data, index) => insert.run([
                index, ...columns.map(([name, type]) => reportSqlValue(data[name], type)),
            ]));
        } finally {
            insert.free();
        }
        db.run('COMMIT; PRAGMA query_only = ON');
        return db;
    } catch (error) {
        db.close();
        throw error;
    }
}

function queryReportSqlRows(db, condition) {
    const statements = db.iterateStatements(`SELECT _report_row FROM matches WHERE (\n${condition}\n)`);
    try {
        const { value: query } = statements.next();
        if (statements.getRemainingSQL().trim()) throw new Error('Enter one WHERE condition, not multiple statements.');
        const indices = [];
        while (query.step()) indices.push(query.get()[0]);
        return indices;
    } finally {
        statements.return();
    }
}

function createReportSqlFilter({ table, columns, rowData, onChange }) {
    const form = document.getElementById('reportSqlFilter');
    const input = document.getElementById('reportSqlCondition');
    const apply = document.getElementById('applyReportSql');
    const clear = document.getElementById('clearReportSql');
    const status = document.getElementById('reportSqlStatus');
    document.getElementById('reportSqlColumns').textContent = columns
        .map(([name, type]) => `${name} (${type})`).join(', ');

    let database;
    let rows;
    let matchingRows;

    function clearFilter() {
        input.value = '';
        input.removeAttribute('aria-invalid');
        status.textContent = '';
        matchingRows = undefined;
        onChange();
    }

    clear.addEventListener('click', clearFilter);
    form.addEventListener('submit', async event => {
        event.preventDefault();
        if (apply.disabled) return;
        const condition = input.value.trim();
        if (!condition) {
            clearFilter();
            return;
        }

        input.readOnly = apply.disabled = clear.disabled = true;
        status.textContent = 'Applying SQL filter…';
        try {
            if (!database) {
                const SQL = await initSqlJs();
                // Index the physical rows once; match IDs can be shared by duplicate rows.
                rows = Array.from(table.tBodies[0].rows);
                database = createReportSqlDatabase(SQL, columns, rows.map(row => rowData.get(row)));
            }
            matchingRows = new Set(queryReportSqlRows(database, condition).map(index => rows[index]));
            input.removeAttribute('aria-invalid');
            status.textContent = 'SQL filter active.';
            onChange();
        } catch (error) {
            input.setAttribute('aria-invalid', 'true');
            status.textContent = `${error.message}${matchingRows ? ' Previous SQL filter still active.' : ''}`;
        } finally {
            input.readOnly = apply.disabled = clear.disabled = false;
        }
    });

    return { matches: row => !matchingRows || matchingRows.has(row) };
}

if (typeof module === 'object' && module.exports) {
    module.exports = { reportSqlColumns, reportSqlRow, createReportSqlDatabase, queryReportSqlRows, createReportSqlFilter };
}
