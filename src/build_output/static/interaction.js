// Keep panel settings separate from the match data. An unavailable panel keeps
// its settings for the next match that can show it.
const panelViews = new WeakMap();

function getPanelView(panel, defaultView) {
    return panelViews.get(document.getElementById(`${panel}Eye`))?.current ?? defaultView;
}

function isPanelHidden(panel, defaultHidden) {
    return getPanelView(panel, defaultHidden ? 'Hidden' : 'Shown') === 'Hidden';
}

function setPanelView(panel, current, views = []) {
    const eye = document.getElementById(`${panel}Eye`);
    const heading = eye.parentElement;
    let viewSelect = heading.querySelector('.panel-view-select');
    heading.hidden = views.length === 0;
    if (!views.length) {
        viewSelect?.remove();
        eye.onclick = null;
        return;
    }

    const visibleViews = views.filter(([name]) => name !== 'Hidden');
    const expanded = current !== 'Hidden';
    const title = heading.firstElementChild.textContent;
    const lastVisible = expanded ? current : panelViews.get(eye)?.lastVisible;
    const savedView = visibleViews.find(([name]) => name === lastVisible) ?? visibleViews[0];
    panelViews.set(eye, { current, lastVisible: savedView[0] });
    eye.title = expanded ? `Hide ${title}` : `Show ${title}`;
    eye.setAttribute('aria-label', eye.title);
    eye.setAttribute('aria-expanded', String(expanded));
    eye.onclick = expanded ? views.find(([name]) => name === 'Hidden')[1] : savedView[1];

    if (visibleViews.length < 2) {
        viewSelect?.remove();
        return;
    }

    if (!viewSelect) {
        viewSelect = document.createElement('select');
        viewSelect.className = 'panel-view-select';
        viewSelect.setAttribute('aria-label', `${title} view`);
        viewSelect.setAttribute('aria-controls', eye.getAttribute('aria-controls'));
        eye.after(viewSelect);
    }
    const names = visibleViews.map(([name]) => name);
    if (names.length !== viewSelect.options.length || names.some((name, index) => name !== viewSelect.options[index].value)) {
        viewSelect.replaceChildren(...names.map(name => new Option(name, name)));
    }
    viewSelect.hidden = !expanded;
    viewSelect.value = savedView[0];
    viewSelect.onchange = () => visibleViews.find(([name]) => name === viewSelect.value)?.[1]();
}

function setPanelVisibility(panel, hidden, show, hide) {
    setPanelView(panel, hidden ? 'Hidden' : 'Shown', [['Shown', show], ['Hidden', hide]]);
}

function initReportControlPanels() {
    // The candidate generation panel only exists in the ordinary Nerpa report,
    // and starts collapsed because it is long and only needed now and then.
    const panels = [
        ['sqlFilter', false], ['customFilters', false],
        ['matchListView', false], ['candidateGeneration', false],
    ];
    for (const [panel, initiallyHidden] of panels) {
        const eye = document.getElementById(`${panel}Eye`);
        if (!eye) continue;
        const contents = eye.getAttribute('aria-controls').split(' ').map(id => document.getElementById(id));
        function setHidden(hidden) {
            for (const content of contents) content.hidden = hidden;
            setPanelVisibility(panel, hidden, () => setHidden(false), () => setHidden(true));
        }
        setHidden(initiallyHidden);
    }
}

// -- local variables --
const svgns = "http://www.w3.org/2000/svg";
// --- Module Viewer ---

function initModuleViewer(nrpID, bgcID, alignment) {
    const frame = document.getElementById('moduleViewerContainer');
    const genome = document.getElementById('moduleViewerBGCDiv');
    const activation = document.getElementById('moduleViewerAlignDiv');

    function setParentHidden(hidden) {
        frame.style.display = hidden ? 'none' : 'block';
        setPanelVisibility('module', hidden, () => setParentHidden(false), () => setParentHidden(true));
    }

    const withTable = 'With specificity table';
    const withoutTable = 'Without specificity table';

    function initSubpanel(panel, content, render, initialView) {
        const views = [withTable, withoutTable, 'Hidden'].map(view => [view, () => show(view)]);
        let drawnView;

        function show(view) {
            content.style.display = view === 'Hidden' ? 'none' : 'block';
            setPanelView(panel, view, views);
            // Reopening the subpanel keeps the existing drawing and its highlights.
            if (view === 'Hidden' || view === drawnView) return;
            try {
                render(bgcID, nrpID, alignment, view === withTable ? 'table' : 'hidden');
                drawnView = view;
            } catch (error) {
                console.error('Failed to draw Module viewer', error);
                frame.style.display = 'none';
                setPanelView('module');
            }
        }

        show(getPanelView(panel, initialView));
    }

    setParentHidden(isPanelHidden('module', false));
    initSubpanel('moduleAlign', activation, drawModulesAlign, withTable);
    // A collapsed parent still needs fresh subpanels; an unavailable one does not.
    if (!document.getElementById('moduleEye').parentElement.hidden) {
        initSubpanel('moduleBGC', genome, drawModulesBGC, 'Hidden');
    }
}

const specificityDistributionViews = new Map([
    ["hidden", {
        minimumWidth: 0,
        render: () => undefined,
    }],
    ["table", {
        minimumWidth: 92,
        render: drawSpecificityDistributionTable,
    }],
    ["aligned-table", {
        minimumWidth: 92,
        render: drawAlignedSpecificityDistributionTable,
    }],
]);

function getSpecificityDistributionView(viewName){
    const view = specificityDistributionViews.get(viewName);
    if(view === undefined){
        throw new Error(`Unknown specificity distribution view: '${viewName}'.`);
    }
    return view;
}

function simplifyDistribution(
    distribution,
    maxEvents = undefined,
    minProbability = 0.0,
){
    const rankedEvents = Object.entries(distribution)
        .sort((left, right) => right[1] - left[1]);

    const eventLimit = maxEvents === undefined ?
        rankedEvents.length
        : maxEvents;

    const displayedEvents = rankedEvents
        .filter(([, probability]) => probability >= minProbability)
        .slice(0, eventLimit);

    const displayedNames = new Set(
        displayedEvents.map(([event]) => event)
    );
    const restProbability = rankedEvents
        .filter(([event]) => !displayedNames.has(event))
        .reduce(
            (total, [, probability]) => total + probability,
            0.0,
        );

    if(restProbability > 0){
        displayedEvents.push(["rest", restProbability]);
    }
    return displayedEvents;
}

function drawSpecificityDistributionTable(module, distribution, geometry){
    if(!distribution || Object.keys(distribution).length === 0){
        return undefined;
    }
    const rows = simplifyDistribution(
        distribution,
        specificity_predictions_view_config.max_events,
        specificity_predictions_view_config.min_probability,
    );
    return drawSpecificityRows(module, rows, geometry);
}

function drawAlignedSpecificityDistributionTable(module, distribution, geometry, matchedResidue){
    const entries = Object.entries(distribution ?? {});
    if(entries.length === 0 && !matchedResidue){
        return undefined;
    }

    const ranked = entries.sort((left, right) => right[1] - left[1]);
    const rows = ranked.filter(([residue, probability]) =>
        residue !== matchedResidue && probability >= 0.05
    ).slice(0, 3);
    if(matchedResidue){
        const probability = ranked.find(([residue]) => residue === matchedResidue)?.[1];
        rows.push([matchedResidue, probability]);
        rows.sort((left, right) => (right[1] ?? -1) - (left[1] ?? -1));
    }

    const shown = new Set(rows.map(([residue]) => residue));
    const rest = ranked.reduce((sum, [residue, probability]) =>
        shown.has(residue) ? sum : sum + probability, 0
    );
    rows.push(["rest", entries.length > 0 ? rest : undefined]);
    return drawSpecificityRows(module, rows, geometry, matchedResidue);
}

function drawSpecificityRows(module, rows, geometry, matchedResidue){
    if(rows.length === 0){
        return undefined;
    }

    const rowHeight = 17;
    const tableY = geometry.y + 70;
    const table = document.createElementNS(svgns, "g");
    table.setAttribute("class", "module-distribution module-distribution-table");

    rows.forEach(([residue, probability], rowIndex) => {
        const rowY = tableY + rowIndex * rowHeight;
        const textColor = residue === matchedResidue ? "#b00000" : "#333333";
        const background = document.createElementNS(svgns, "rect");
        background.setAttribute("x", geometry.x);
        background.setAttribute("y", rowY);
        background.setAttribute("width", geometry.length);
        background.setAttribute("height", rowHeight);
        background.setAttribute(
            "fill",
            residue === "rest" ? "#e0e0e0" : "#f7f7f7",
        );
        background.setAttribute("stroke", "#999999");
        background.setAttribute("stroke-width", "0.5");
        table.appendChild(background);

        const residueText = document.createElementNS(svgns, "text");
        residueText.setAttribute("x", geometry.x + 4);
        residueText.setAttribute("y", rowY + rowHeight / 2);
        residueText.setAttribute("font-family", "Arial");
        residueText.setAttribute("font-size", "10");
        residueText.setAttribute("fill", textColor);
        residueText.setAttribute("dominant-baseline", "central");
        residueText.textContent = residue;
        table.appendChild(residueText);

        const probabilityText = document.createElementNS(svgns, "text");
        probabilityText.setAttribute(
            "x",
            geometry.x + geometry.length - 4,
        );
        probabilityText.setAttribute("y", rowY + rowHeight / 2);
        probabilityText.setAttribute("font-family", "Arial");
        probabilityText.setAttribute("font-size", "10");
        probabilityText.setAttribute("fill", textColor);
        probabilityText.setAttribute("text-anchor", "end");
        probabilityText.setAttribute("dominant-baseline", "central");
        probabilityText.textContent = probability?.toFixed(2) ?? "—";
        table.appendChild(probabilityText);
    });

    module.appendChild(table);
    return tableY + rows.length * rowHeight;
}

function drawModulesAlign(bgcID, nrpID, alignment, distributionView = "hidden"){
    const svg = document.getElementById("moduleViewerAlign");

    const bgcKey = bgcID.constructor == Object ? makeBgcKey(bgcID) : bgcID;
    const match = data.find(item =>
                            makeBgcKey(item["bgc_variant_id"]["bgc_id"]) === bgcKey &&
                            item["nrp_variant_id"]["nrp_id"] === nrpID);
    
    const genes = prepareGenesAlign(bgcKey, alignment ?? match.alignment);
    const view = distributionView === "table" ? "aligned-table" : distributionView;
    const drawData = buildDrawData(genes, false, view);

    const lastGene = drawData.at(-1);
    svg.setAttribute("width", lastGene ? lastGene.position.x + lastGene.length + 15 : 0);
    svg.innerHTML = "";

    drawModuleViewer(drawData, svg, view);
    addClickHandler(svg);
}

function drawModulesBGC(bgcID, nrpID, alignment, distributionView = "table"){
    const svgBGC = document.getElementById("moduleViewerBGC");

    const bgcKey = bgcID.constructor == Object ? makeBgcKey(bgcID) : bgcID;
    const match = data.find(item =>
                            makeBgcKey(item["bgc_variant_id"]["bgc_id"]) === bgcKey &&
                            item["nrp_variant_id"]["nrp_id"] === nrpID);
     
    const genes = prepareGenesBGC(bgcKey, alignment ?? match.alignment);

    const drawData = buildDrawData(genes, true, distributionView);

    const lastGene = drawData[drawData.length - 1];
    const viewerWidth = lastGene.position.x + lastGene.length + 15;
    svgBGC.setAttribute("width", viewerWidth);
    svgBGC.innerHTML = "";

    drawModuleViewer(drawData, svgBGC, distributionView);
    addClickHandler(svgBGC);
}
function prepareGenesAlign(bgcKey, alignments){
    const genesMatch = structuredClone(bgcModuleIndex.get(bgcKey));
    const genes = [];
    let pendingAlignments = undefined;
    let lastGeneID = undefined;

    // assign each module its corresponding alignment 

    // To determine the order of genes and modules in the Module Viewer (alignment order), 
    // the genes of the BGC are arranged according to their occurrence in the alignments.
    // A gene may occur multiple times if it is reused in the NRPS.

    // The alignments are processed sequentially. Alignments belonging to
    // the same gene are collected in pendingAlignments. When a new gene
    // occurrence starts (a new gene or a reset in A-domain index), the collected
    // alignments are assigned to the modules of the previous gene.
    // This process is repeated until all alignments have been processed.

    for(const al of alignments){
        // no A domain idx -> no module
        if(al["A-domain_idx"] === "---") {
            continue;
        }
        // init pendingAlignmets and lastGeneID
        if(pendingAlignments === undefined) {
            pendingAlignments = [al];
            lastGeneID = al.Gene;
            continue;
        }
        
        if (al.Gene !== lastGeneID || al["A-domain_idx"] <= pendingAlignments.at(-1)["A-domain_idx"]) {
            const g = structuredClone(genesMatch.find(item => item.gene_id === lastGeneID));
            assignAlignmentToGene(g, pendingAlignments);
            genes.push(g);

            // reinit pendingAlignmets and lastGeneID
            pendingAlignments = [al];
            lastGeneID = al.Gene;

        } else {
            pendingAlignments.push(al);
        }
    }

    // assign alignmnet to modules of last gene 
    if (!pendingAlignments) return genes;
    const g = genesMatch.find(item => item.gene_id === lastGeneID);
    assignAlignmentToGene(g, pendingAlignments);
    genes.push(g);

    return genes;
}

function assignAlignmentToGene(gene, alignment) {
    const byDomain = new Map(alignment.map(step => [step['A-domain_idx'], step]));
    let domainIndex = 0;
    for (const module of gene.modules) {
        module.alignment = module.a_domain === null ? undefined : byDomain.get(domainIndex++);
    }
}

function prepareGenesBGC(bgcKey, alignments){
    const genes = structuredClone(bgcModuleIndex.get(bgcKey));

    // assign each module its corresponding alignment
    // a module could have multiple alignments if it reused in the NRPS (applies only for BGC order)
    for(const g of genes){
        let idx = 0;
        for(const m of g.modules){
            if(m.a_domain === null) {
                m.alignment = [];
            } else {
                m.alignment = alignments.filter(
                    item =>
                            item.Gene === g.gene_id &&
                            item["A-domain_idx"] === idx
                );
                idx ++;
            }
        }
    }
    return genes
}
function buildDrawData(
    geneList,
    r = false,
    distributionViewName = "hidden",
){
    // r indicates if the gene could be reversed (only in BGC order possible)
    /* gene object
    {
        id: Number,
        postion:  {x: Number, y: Number},
        length: Number (in px),
        displayed: Bool,
        nid: Number, (if of graph nodes matched to  all modules)
        reversed: Bool,
        modules: Array<Module>
    }
    module object
    {
        id: Number,
        nid: Number, (id of graph nodes and molecules)
        domains: Array<String>,
        residue: String,
        displayed: Boolean,
        postion:  {x: Number, y: Number},
        length: Number,
        rad: Number,
    }
    */
    const radFixed = 20; // radius of domain circles
    const dist = 15;   // distance between modules
    const yFixed = 75;
    const distributionView = getSpecificityDistributionView(
        distributionViewName
    );

    let drawData = []; // 

    for(const g of geneList){ 
        let gene ={
            id: g.gene_id,                         
            position: {x: undefined, y: yFixed},                          
            length: undefined,  
            displayed: true,  
            nid: undefined,
            reversed: g.coords.strand === 'REVERSE' && r,
            modules: g.modules.map((m, idx)=> {
                return{
                    // m["a_domain"] === null means the module is most likely a PKS/no NRPS module and therefore displayed in pale color
                    // module ids should start at 1; Nerpa starts at 0. This may (but does not have to) be changed when Nerpa is adapted.
                    id: idx + 1,
                    nid: m["a_domain"] != null ? 
                                (r ? m.alignment.map(al => al["rBAN_idx"]) : (m.alignment?.rBAN_idx ?? '---')): [''],
                    domains: m.domains_sequence, 
                    residue: selectResidue(m, r),
                    specificityDistribution: m.specificity_distribution,
                    matchedResidue: r || m.alignment?.NRP_residue === '---' ? undefined : m.alignment?.NRP_residue,
                    displayed: m["a_domain"] != null,        
                    position: {x: undefined, y: yFixed}, 
                    length: Math.max(
                        m.domains_sequence.length * radFixed * 2,
                        m["a_domain"] !== null ?
                            distributionView.minimumWidth
                            : 0,
                    ),
                    rad: radFixed,
                    skipped: !r && m.a_domain !== null && !Number.isInteger(m.alignment?.rBAN_idx),
                };
            }),              
        };
        gene.length = gene.modules.reduce((c,m) => c + m.length + dist, -dist);
        drawData.push(gene);
    }
    // calc positions of genes and modules
    let xGene = 0;
    for(const gObj of drawData){
        gObj.position.x = xGene + dist;
        xGene = xGene + dist + gObj.length;

        let xModule = gObj.position.x;
        if(gObj.reversed) gObj.modules.reverse();
        let allNotDisplayed = true;
        for(const mObj of gObj.modules){
            if(mObj.displayed) allNotDisplayed = false;
            mObj.position.x = xModule;
            xModule = xModule + dist + mObj.length;
        }
        gObj.displayed = !allNotDisplayed;
        gObj.nid = gObj.modules.map(m => m.nid).flat();
    }

    return drawData;
}
function drawModuleViewer(
    drawData,
    svg,
    distributionViewName = "hidden",
){
    const distributionView = getSpecificityDistributionView(
        distributionViewName
    );
    let viewerBottom = 145;

    for(const g of drawData){
        for (const m of g.modules){
            const moduleBottom = drawModule(
                g.id,
                m.id,
                m.nid,
                m.position.x,
                m.position.y,
                m.length,
                m.domains,
                m.residue,
                m.specificityDistribution,
                m.displayed,
                m.skipped,
                m.rad,
                svg,
                distributionView,
                m.matchedResidue,
            );
            viewerBottom = Math.max(viewerBottom, moduleBottom);
        }
        drawGeneArrow(g.id, g.nid, g.position.x, g.position.y, g.length, g.displayed, g.reversed, svg);
    }

    svg.setAttribute("height", viewerBottom + 10);
}

function drawModule(
    gid,
    mid,
    nid,
    x,
    y,
    length,
    domains,
    residue,
    specificityDistribution,
    displayed,
    skipped,
    rad,
    svg,
    distributionView,
    matchedResidue,
){
        
    const module = document.createElementNS(svgns, 'g');
    module.setAttribute("id", `M${mid},G${gid},${nid}`);
      
    let i = 0;
    let xi;
    for(const d of domains){
        xi = rad + i * (rad * 2) + x;
        i++;
        const circle = document.createElementNS(svgns, 'circle');
        let y_circ = y;
        let domainName;
        let typeIdx = '';
        switch(d) {
            case 'A':
                circle.setAttribute('fill', `rgb(${179}, ${130}, ${238})`); 
                domainName = 'A';
                break;
            case 'PCP':
                circle.setAttribute('fill', `rgb(${142}, ${189}, ${242})`); 
                domainName = 'CP';
                break;
            case 'E':
                circle.setAttribute('fill', `rgb(${127}, ${127}, ${238})`);  
                domainName = 'E';
                break;
            case 'PKS':
                circle.setAttribute('fill', `rgb(${242}, ${201}, ${76})`);
                domainName = 'PKS';
                break;
            // C domain
            case 'C_STARTER':
                typeIdx = 'St';
                circle.setAttribute('fill', `rgb(${128}, ${128}, ${240})`); 
                domainName = 'C';
                break;
            case 'C_LCL':
                typeIdx = 'LCL';
                circle.setAttribute('fill', `rgb(${128}, ${128}, ${240})`); 
                domainName = 'C';
                break;
            case 'C_DCL':
                typeIdx = 'DCL';
                circle.setAttribute('fill', `rgb(${128}, ${128}, ${240})`); 
                domainName = 'C';
                break;
            case 'C_DUAL':
                typeIdx = 'DUAL';
                circle.setAttribute('fill', `rgb(${128}, ${128}, ${240})`); 
                domainName = 'C';
                break; 
            case 'C':
                circle.setAttribute('fill', `rgb(${128}, ${128}, ${240})`); 
                domainName = 'C';
                break;
            case 'TE_TD':
                circle.setAttribute('fill', `rgb(${245}, ${187}, ${238})`);
                domainName = 'TE'; 
                break;
            case 'TE':
                circle.setAttribute('fill', `rgb(${245}, ${187}, ${238})`);
                domainName = 'TE'; 
                break;
            case 'TD':
                circle.setAttribute('fill', `rgb(${245}, ${187}, ${238})`);
                domainName = 'TD'; 
                break;
            case 'MT':
                circle.setAttribute('fill', `rgb(${213}, ${213}, ${213})`); 
                y_circ = y - 12;
                domainName = 'nMT';
                break;
            default:
                throw new Error(`'${d}' is no domain.`);
        }
        circle.setAttribute('cx', xi);
        circle.setAttribute('cy', y_circ);
        circle.setAttribute('r', rad); 
        circle.setAttribute('stroke', 'black');
        module.appendChild(circle);
        // domain text
        const letter = document.createElementNS(svgns, 'text');
        letter.setAttribute('x', xi);
        letter.setAttribute('y', y_circ );
        letter.setAttribute('font-family', 'Arial');
        letter.setAttribute('font-size', '16');
        letter.setAttribute('fill', 'black');
        letter.setAttribute('text-anchor', 'middle');
        letter.setAttribute('dominant-baseline', 'central');
        letter.textContent = domainName;
        const type = document.createElementNS(svgns, "tspan");
        type.textContent = typeIdx;
        type.setAttribute("baseline-shift", "sub");
        type.setAttribute("font-size", "60%");
        letter.appendChild(type);
        module.appendChild(letter);
    }
    // line below domains
    const line = document.createElementNS(svgns, 'line');
    line.setAttribute('x1', x);
    line.setAttribute('y1', y + 30);
    line.setAttribute('x2', length + x);
    line.setAttribute('y2', y + 30);
    line.setAttribute('stroke', 'black');
    line.setAttribute('stroke-width', '1.5');
    module.appendChild(line);
    // id + residue description
    const idMod = document.createElementNS(svgns, 'text');
    idMod.setAttribute('x', length / 2 + x);
    idMod.setAttribute('y', y + 40);
    idMod.setAttribute('font-family', 'Arial');
    idMod.setAttribute('font-size', '16');
    idMod.setAttribute('fill', 'black');
    idMod.textContent = `M${mid}`;
    idMod.setAttribute('text-anchor', 'middle');
    idMod.setAttribute('dominant-baseline', 'central');
    module.appendChild(idMod);
    const res = document.createElementNS(svgns, 'text');
    res.setAttribute('x', length / 2 + x);
    res.setAttribute('y', y + 56);
    res.setAttribute('font-family', 'Arial');
    res.setAttribute('font-size', '15');
    res.setAttribute('fill', `rgb(${85}, ${85}, ${85})`);
    res.setAttribute('text-anchor', 'middle');
    res.setAttribute('dominant-baseline', 'central');
    res.textContent = residue;
    module.appendChild(res);

    // brackets if module is skipped
    if(skipped){
        const bracketL = document.createElementNS(svgns, 'path');
        bracketL.setAttribute("d", `M ${x + 5} ${y + 61} L${x - 3} ${y + 61} L${x - 3} ${y - 30} L${x + 5} ${y - 30}`);
        bracketL.setAttribute('fill', 'none');
        bracketL.setAttribute('stroke', '#cc5253');
        bracketL.setAttribute('stroke-width', '1');
        module.appendChild(bracketL);
        const bracketR = document.createElementNS(svgns, 'path');
        bracketR.setAttribute("d", `M ${x + length - 5} ${y + 61} L${x + length + 3} ${y + 61} L${x + length + 3} ${y - 30} L${x + length - 5} ${y - 30}`);
        bracketR.setAttribute('fill', 'none');
        bracketR.setAttribute('stroke', '#cc5253');
        bracketR.setAttribute('stroke-width', '1');
        module.appendChild(bracketR); 
        const skipWord = document.createElementNS(svgns, 'text');
        skipWord.setAttribute('x', length / 2 + x);
        skipWord.setAttribute('y', y - 30);
        skipWord.setAttribute('font-family', 'Arial');
        skipWord.setAttribute("font-size", "60%");
        skipWord.setAttribute('fill', '#cc5253');
        skipWord.setAttribute('text-anchor', 'middle');
        skipWord.setAttribute('dominant-baseline', 'central');
        skipWord.textContent = 'skipped';
        module.appendChild(skipWord); 
    }
    
    const distributionBottom = distributionView.render(
        module,
        specificityDistribution,
        {x, y, length},
        matchedResidue,
    );

    if(!displayed) {
        module.setAttribute("opacity", "0.3");
        module.setAttribute("displayed", "false");
    }
    module.displayed = displayed;
    svg.appendChild(module);

    return Math.max(y + 61, distributionBottom ?? 0);
}

function drawGeneArrow(id, nid, x, y, length, displayed, reversed, svg){
    const geneEnd = x + length;
    const geneStart = x;
    let arrowStart = x;
    let arrowhead = x + length;
    let arrowlineEnd = x + (length * 0.9);
    const geneArr = document.createElementNS(svgns, 'g');
    geneArr.setAttribute("id", `G${id},${nid}`);

    // draw arrow
    const arrow = document.createElementNS(svgns, 'path');
    if(reversed){
        arrowStart = geneEnd;
        arrowhead = geneStart;
        arrowlineEnd = geneEnd - (length * 0.9);
    }
    let d = ` M ${arrowStart} ${y - 60} L ${arrowlineEnd} ${y - 60} L ${arrowlineEnd} ${y - 65} L ${arrowhead} ${y - 50} L ${arrowlineEnd} ${y - 35} L ${arrowlineEnd} ${y - 40} L ${arrowStart} ${y - 40} Z`;
    arrow.setAttribute("d", d);
    arrow.setAttribute('fill', 'black');
    geneArr.appendChild(arrow);

    // set arrow description
    const arrowDes = document.createElementNS(svgns, 'text');
    arrowDes.setAttribute('x',  geneStart + (length / 2));
    arrowDes.setAttribute('y', y - 50);
    arrowDes.setAttribute('font-family', 'Arial');
    arrowDes.setAttribute('font-size', '14');
    arrowDes.setAttribute('fill', 'white');
    arrowDes.setAttribute('text-anchor', 'middle');
    arrowDes.setAttribute('dominant-baseline', 'central');
    // 1 letter ≈ 7px
    if(id.length * 7 > length) {    
        // gene description exceeds length of gene arrow
        const separator = "...";
        const available = (length / 7 ) - separator.length;
        const prefixLength = Math.floor(available / 2);
        const suffixLength = available  - prefixLength;
        const preffix = id.slice(0, prefixLength) 
        const suffix =  id.slice(-suffixLength);
        arrowDes.textContent = preffix + separator + suffix;
    }
    else { 
        arrowDes.textContent = id;
    }
    geneArr.appendChild(arrowDes);

    if(!displayed) {
        geneArr.setAttribute("opacity", "0.3");
        geneArr.setAttribute("displayed", "false");
    }
    geneArr.displayed = displayed;
    svg.appendChild(geneArr);
}

function splitId(id){
    const split = id.split(',');

    const sDict = {};
    sDict.nid = [];
    for(const s of split){
        if(s.startsWith("M")) sDict.mid = s;
        else if(s.startsWith("G")) sDict.gid = s.slice(1);
        else sDict.nid.push(s);
    }
    
    return sDict;
}

function selectResidue(m, bgc){
    // module in BGC order can have multiple alignments but all have same 'Top_scoring_residues' 
    const alignment = Array.isArray(m.alignment) ? m.alignment[0] : m.alignment;
    if (!alignment) return m.a_domain === null ? 'x' : 'unk';
    if(bgc){
        return (
            m["a_domain"] != null ?
                ( 
                    alignment["Top_scoring_residues"] != "---" && alignment["Top_scoring_residues"] != "_UNKNOWN"  ?
                    ( 
                        m["domains_sequence"].includes('E') ?
                            `D-${alignment["Top_scoring_residues"]}`
                        : alignment["Top_scoring_residues"] 
                    )
                    : 'unk'
                )
            : 'x'  
        )
    } else {
        return (
            m["a_domain"] != null ?
                (
                    alignment["Top_scoring_residues"] != "---" && alignment["Top_scoring_residues"] != "_UNKNOWN"  ?
                    (
                        alignment["Modifying_domains"] ===  "---" ?
                            alignment["Top_scoring_residues"] 
                        : `D-${alignment["Top_scoring_residues"]}`
                    )
                    : 'unk'
                )
            : 'x'  
        )
    }
}

function addClickHandler(svg){
    svg.childNodes.forEach(c => {
        const nid = splitId(c.id).nid.filter(n => n != '');
        if(nid.length > 0){
            c.addEventListener('click', e => {
                // ‘clicked’ attribute helps ‘select’ function to determine which module/gen was selected.
                c.setAttribute('clicked', 'true');
                select(nid);
                c.removeAttribute('clicked');
            });
        }
    });
}
// --- Graph ---

// -- graph variables -- 
let network;

// a lookup dictionary: node ID -> node label
const nodeIdLabel = new Map(); 

function drawGraph(nrpID){
    const graphData = monomer_graph[nrpID];
  
    const vis_network = buildVisGraph(graphData.nodes, graphData.edges, "graphImage");
    network = vis_network;

    network.addEventListener('click',  e => {
        if(e.nodes.length === 0){ 
            deselect();
            network.fit();
        } else {
            select(e.nodes);
        }
    });

    maxZoomGraph();

    // helps 'selectMol' functions 
    nodeIdLabel.clear();
    for(const entry of graphData.nodes){
        nodeIdLabel.set(entry.id, entry.monomer_key ?? entry.label);
    }
}

function buildVisGraph(nodes_set, edges_set, graph_div_id){
    const vis_nodes = new vis.DataSet(
                 nodes_set.map(n => ({...n}))
            );
    const vis_edges = new vis.DataSet(
                edges_set.map(e => ({...e}))
            );
    
    const graph_div = document.getElementById(graph_div_id);
    const graph_data = { "nodes": vis_nodes, "edges": vis_edges };
    const graph_options = { 
        physics: { enabled: false},
        edges: {
            arrows: {
                to: {enabled: true, scaleFactor: 1.5, type: 'arrow'},
            },
            smooth: {
                enabled: true,
                type: 'dynamic', 
                roundness: 0.5      
            },
            arrowStrikethrough: false,
        },
        interaction:{
            zoomView: true,
            multiselect: true,
            dragNodes: true,
            dragView: true,
        },
        nodes:{
            font: {
                multi: true,
                ital:{
                    size:12,
                    vadjust: 10
                }
            }
        }
    };
    const vis_network = new vis.Network(graph_div, graph_data, graph_options);

    vis_network.nodes = vis_nodes;
    vis_network.edges = vis_edges;

    return vis_network
}

function maxZoomGraph(){
    // this code is from https://github.com/visjs/vis-network/issues/574 as vis-network has no minZoom 
    let lastPosition = null;
    const max_zoom = 2;
    const min_zoom = 0.3;
    network.on("zoom", function (params) {
        if (params.scale < min_zoom|| params.scale > max_zoom) { // adjust this value according to your requirement
            network.moveTo({
            position: lastPosition, // use the last position before zoom limit
            scale: params.scale > max_zoom ? max_zoom : min_zoom // this scale prevents zooming out beyond the desired limit
            });
        } else {
            // store the current position as the last position before zoom limit
            lastPosition = network.getViewPosition();
        }
        });
        // on pan, store the current position
        network.on("dragEnd", function () {
        lastPosition = network.getViewPosition();
    });
}
function increaseTranparency(nodeIDs, networkNodes = network.nodes, networkEdges = network.edges){
    // reset
    networkNodes.get().forEach(n => networkNodes.update({ id: n.id, opacity: 1, font: '26 arial black'}));
    networkEdges.get().forEach(e => networkEdges.update({id: e.id, color: e.color === '#E0A59D' || e.color === 'red' ?'red' : 'blue'}));
    // color graph transparent expect selected node
    if(!(nodeIDs.length === 0)){
        networkNodes.get().forEach(n => !nodeIDs.includes(n.id) && n.id >= 0 ? networkNodes.update({ id: n.id, opacity: 0.3, font: '26 arial #D3D3D3'}) : '');
        networkEdges.get().forEach(e => networkEdges.update({id: e.id, color: e.color === 'red' ? '#E0A59D' : '#94ACD4'}));
    }
}

// --- Molecule ---
// -- molecule variables --
let molCanvas;

function drawMolecule(data, canvasID = 'moleculeImageCanvas'){
    const canvas = document.getElementById(canvasID);
    canvas.innerHTML = "";
    canvas.style.transform = '';
    const rect = canvas.parentElement.getBoundingClientRect();
    const viewer = new ChemDoodle.ViewerCanvas(canvasID, Math.round(rect.width), Math.round(rect.height));
    if (canvasID === 'moleculeImageCanvas') molCanvas = viewer;
    
    const mol = new ChemDoodle.io.JSONInterpreter().molFrom(data);
    mol.selected = false; // required for 'hideLabels' function, to keep selection status when repainted
    mol.highlightBonds = data.highlightBonds;
    mol.highlightAtomColors = data.highlightAtomColors;
    mol.monomers = data.monomers;

    for(const atom of mol.atoms){
        // check if the atom displays the label of the monomer
        if(atom.label.includes('_')) {  
            // Keep the residue label for when the panel cycles back to a labeled view.
            atom.altLabel = atom.label;
            atom.residue = atom.label;
            atom.label = 'C';
        }    
    }
  
    viewer.styles.bonds_width_2D = .9;
    viewer.styles.bonds_saturationWidthAbs_2D = 2.6;
    viewer.styles.bonds_hashSpacing_2D = 2.5;
    viewer.styles.atoms_font_size_2D = 10;
    viewer.styles.atoms_font_families_2D = ['Helvetica', 'Arial', 'sans-serif'];
    viewer.styles.backgroundColor = 'transparent';

    const bondLen = getMaxBondLen(mol, viewer.width, viewer.height);
    mol.scaleToAverageBondLength(bondLen);
    viewer.loadMolecule(mol);
    paintMolecule(mol, viewer);

    enableZoomMol(canvas, mol);
    if (viewer === molCanvas) window.addEventListener('resize', resizeMol);
    return viewer;
}

function resizeMol(){
    if(molCanvas === undefined) return;

    const mol = molCanvas.getMolecule();
    const div = document.getElementById('moleculeImage');
    const width = Math.round(div.offsetWidth);
    const height = Math.round(div.offsetHeight);
    if (!width || !height) return; // The molecule view may be hidden.
    const maxBondLen = getMaxBondLen(mol, width, height);
    mol.scaleToAverageBondLength(maxBondLen);
    molCanvas.resize(width,height);
    molCanvas.loadMolecule(mol);

    if(mol.selected){
        selectMol(mol.selected);
    } else {
        paintMolecule(mol); 
    }
}

function getMaxBondLen(mol, width, height){
    const dim = mol.getDimension();
    const padding = 10;

    const maxWidth = width - padding;
    const maxHeight = height - padding;

    const scale = Math.min(
        maxWidth / dim.x,
        maxHeight / dim.y
    );

    const safescale = scale * 0.9;

    const current = mol.getAverageBondLength();

    const target = current * safescale;

    return target;
}

function paintMolecule(mol, viewer = molCanvas){
        const colorCanvas = document.getElementById(viewer.id);
        const ctx = colorCanvas.getContext("2d");
        ctx.globalCompositeOperation='destination-over'; 
        for(const bond of mol.bonds){
            // somehow ChemDoodle does not assign a tmpid to the first atom
            if(!bond.tmpid) bond.tmpid = 0;                      
            if(!bond.a1.tmpid) bond.a1.tmpid = 0;   
            if(!bond.a2.tmpid) bond.a2.tmpid = 0;   
            if(!mol.highlightBonds.includes(bond.tmpid)) continue;
            bond.a1.backgroundColor = mol.highlightAtomColors[bond.a1.tmpid];
            bond.a2.backgroundColor = mol.highlightAtomColors[bond.a2.tmpid];
            bond.backgroundColor = mol.highlightAtomColors[bond.a1.tmpid];
            colorAtom(bond.a1, 0, viewer);
            colorAtom(bond.a2, 0, viewer);
            colorBond(bond, 0, viewer);
        }
        ctx.fillStyle = "white"; 
        ctx.fillRect(0, 0, colorCanvas.width, colorCanvas.height);
}   

function colorAtom(atom, saturation = 0, viewer = molCanvas){
    const ctx = document.getElementById(viewer.id).getContext("2d");
    ctx.globalCompositeOperation='destination-over';  
    let label = atom.label;
    if (!(atom.altLabel ===  undefined)) {
        label = atom.altLabel;
    }
    if (label === 'C') return; 
    const color = atom.backgroundColor; 
    const x = atom.x;
    const y = atom.y;
    
    const h = viewer.styles.atoms_font_size_2D;
    ctx.font = `${h}px Arial`;
    const l = ctx.measureText(label).width;
    
    ctx.strokeStyle = `rgb(${color[0] * 255 + saturation}, ${color[1] * 255 + saturation}, ${color[2] * 255 + saturation})`; 
    ctx.lineWidth = h;  
    ctx.lineCap = "round";
    ctx.beginPath();
    ctx.moveTo(x - l/2 + h * 0.25, y);
    ctx.lineTo(x + l/2 - h * 0.25, y);
    ctx.stroke();
}

function colorBond(bond, saturation = 0, viewer = molCanvas){
    const ctx = document.getElementById(viewer.id).getContext("2d");
    ctx.globalCompositeOperation='destination-over'; 
    const sX = bond.a1.x;
    const sY = bond.a1.y;
    const eX = bond.a2.x;
    const eY = bond.a2.y;
    const color =  bond.backgroundColor;
    ctx.strokeStyle = `rgb(${color[0] * 255 + saturation}, ${color[1] * 255 + saturation}, ${color[2] * 255 + saturation})`; 
    ctx.lineWidth = viewer.styles.bonds_width_2D * 8;  // background color line should be thicker than bond line
    ctx.lineCap = "round";
    ctx.beginPath();
    ctx.moveTo(sX, sY);
    ctx.lineTo(eX, eY);
    ctx.stroke();
}  

function setResidueLabels(visible){
    const mol = molCanvas.getMolecule();
    for (const atom of mol.atoms) {
        atom.altLabel = visible ? atom.residue : undefined;
    }

    molCanvas.repaint(mol);
    if(mol.selected){
        selectMol(mol.selected);
    } else {
        paintMolecule(mol); 
    }
}

function selectMol(nid, viewer = molCanvas, labels = nodeIdLabel){
    const mol = viewer.getMolecule();
    mol.selected = nid;
    
    // find atoms of selected monomer node in molecule 
    const selected_atoms = new Set();
    for (const id of nid) {
        for (const atom of mol.monomers[labels.get(String(id))] ?? []) selected_atoms.add(atom);
    }
    
    // paint molecule in pale color and selected residue in standard color
    let paleStyle = new ChemDoodle.structures.Styles();
    paleStyle.atoms_color = '#D3D3D3';
    paleStyle.bonds_color = '#D3D3D3';
    paleStyle.bonds_width_2D = .9;
    paleStyle.bonds_saturationWidthAbs_2D = 2.6;
    paleStyle.bonds_hashSpacing_2D = 2.5;
    paleStyle.atoms_font_size_2D = 10;
    let standardStyle = new ChemDoodle.structures.Styles();
    standardStyle.atoms_color = 'black';
    standardStyle.bonds_color = 'black';
    standardStyle.bonds_width_2D = .9;
    standardStyle.bonds_saturationWidthAbs_2D = 2.6;
    standardStyle.bonds_hashSpacing_2D = 2.5;
    standardStyle.atoms_font_size_2D = 10;

    let visited = new Set();
    const selected_bonds = new Set();

    for(const bond of mol.bonds){
        const nonColorBond = !mol.highlightBonds.includes(bond.tmpid)
        if(nonColorBond){
            bond.styles = paleStyle;
            continue;
        }

        if(selected_atoms.has(Number(bond.a1.tmpid)) && selected_atoms.has(Number(bond.a2.tmpid))){
            bond.a1.styles = standardStyle;
            bond.a2.styles = standardStyle;
            bond.styles = standardStyle;
            visited.add(bond.a1);
            visited.add(bond.a2);
            selected_bonds.add(bond);
        } else {
            //‘visited’ ensures that atoms are not assigned the wrong colour when they are connected by a bond leading to other monomers
            if(!visited.has(bond.a1)) bond.a1.styles = paleStyle;
            if(!visited.has(bond.a2)) bond.a2.styles = paleStyle;
            bond.styles = paleStyle;
        }
    }

    viewer.repaint(mol);
    // selected bonds must be painted first to be in the first layer when a molecule is very dense and atoms/bonds overlap
    for(const bond of selected_bonds){
        colorAtom(bond.a1, 0, viewer);
        colorAtom(bond.a2, 0, viewer);
        colorBond(bond, 0, viewer);
    }

    for(const bond of mol.bonds){
        if(!selected_atoms.has(Number(bond.a1.tmpid)) && !selected_atoms.has(Number(bond.a2.tmpid))){
            if(!mol.highlightBonds.includes(bond.tmpid)) continue;
            colorAtom(bond.a1, 60, viewer);
            colorAtom(bond.a2, 60, viewer);
            colorBond(bond, 60, viewer);
        }
    }
    // set background color back to white
    const colorCanvas = document.getElementById(viewer.id);
    const ctx = colorCanvas.getContext("2d");
    ctx.fillStyle = "white"; 
    ctx.fillRect(0, 0, colorCanvas.width, colorCanvas.height);
}

function deselectMol(viewer = molCanvas){
    if (!viewer) return;
    const mol = viewer.getMolecule();
    mol.selected = false;
    let st = new ChemDoodle.structures.Styles();
    st.atoms_color = 'black';
    st.bonds_color = 'black';
    st.bonds_width_2D = .9;
    st.bonds_saturationWidthAbs_2D = 2.6;
    st.bonds_hashSpacing_2D = 2.5;
    st.atoms_font_size_2D = 10;
    
    for(const bond of mol.bonds){
        bond.a1.styles = st;
        bond.a2.styles = st;
        bond.styles = st;
    }
    viewer.repaint(mol);
    paintMolecule(mol, viewer);
}
function enableZoomMol(el,mol){
    // zoom functionality
    el.addEventListener('wheel', e => e.preventDefault(), {passive: false}); 
    let scalefactor = 1;
    let zoom = e => {
        scalefactor += e.deltaY * -0.01;
        scalefactor = Math.max(scalefactor, 1);
        scalefactor = Math.min(2, scalefactor);
        el.style.transition = "transform 0.1s";
        el.style.transform = `scale(${scalefactor})`;
    }
    el.onwheel = zoom;

    // move functionality
    let dragging = false;
    let offsetX = 0;
    let offsetY = 0;
    let startX, startY;

    el.addEventListener('mousedown', e => {
        dragging = true;
        startX = e.clientX;
        startY = e.clientY;
    }
    );
    el.addEventListener('mousemove', e => {
        if(dragging && scalefactor != 1){
            const dx = e.clientX - startX;
            const dy = e.clientY - startY;

            offsetX += dx;
            offsetY += dy;
            el.style.transform = `translate(${offsetX}px, ${offsetY}px) scale(${scalefactor})`;

            startX = e.clientX;
            startY = e.clientY;
        }
    });
    el.addEventListener('mouseup', e => 
        dragging = false
    );
    el.addEventListener('mouseleave', e => 
        dragging = false
    );
}
// -- deselect handling --
function deselect(){
    const hasMSVariant = document.title === 'Nerpa MS Report' && typeof variantNetwork !== 'undefined';
    if (network === undefined && !hasMSVariant && document.title !== 'Nerpa MS Report') return;

    // deselect module viewer
    const svgAlign = document.getElementById("moduleViewerAlign");
    const svgBGC = document.getElementById("moduleViewerBGC");
    for(const el of svgBGC.childNodes){
        if(!el.id || !el.displayed) continue;
        el.setAttribute("opacity", "1");
    }
    for(const el of svgAlign.childNodes){
        if(!el.id || !el.displayed) continue;
        el.setAttribute("opacity", "1");
    }

     // deselect alignment Table
    const alignmentTableBody = document.querySelector('#alignmentTable tbody');
    [...alignmentTableBody['rows']].forEach(r => r.style.cssText = "")

    // The template-free report has no original graph to reset.
    if (network !== undefined) {
        network.selectNodes([]);
        increaseTranparency([]);
    }

    // deselect molecule
    deselectMol();

    if (document.title === 'Nerpa MS Report') {
        resetCandidateSelection();
        if (hasMSVariant) deselectMS();
    }
}
// -- select handling --
function select(nid){
    if (document.title === 'Nerpa MS Report' ? !activeCandidateAlignment : network === undefined) return;

    const svgAlign = document.getElementById("moduleViewerAlign");
    const svgBGC = document.getElementById("moduleViewerBGC");
    let nidString = nid.map(String);
    let nidInt = nid.map(Number);
    const hasInvalidIdx = nidInt.some(Number.isNaN);

    // select module viewer
    const bgcMG = Array.from(svgBGC.children).find(m => m.getAttribute('clicked') === 'true');
    const alignMG = Array.from(svgAlign.children).find(m => m.getAttribute('clicked') === 'true');
    const mvClicked = bgcMG != undefined || alignMG != undefined;
    const clickedGene = bgcMG != undefined ? splitId(bgcMG.id).gid : (alignMG != undefined ? splitId(alignMG.id).gid : '');
    const noNid = nid.includes('---');

    for(const el of svgBGC.childNodes){
        if(!el.id) continue;
        const split = splitId(el.id);
        // If gene/module is selected, but has a non-existent nid (---) (gene encodes skipped module/module is skipped),
        // only genes/modules related to that gene/module should be highlighted (not all modules/genes that have a nid === (---).
        const noNidCondition = noNid && split.gid != clickedGene && mvClicked;
        if(split.nid.some(n => nidString.includes(n)) && !noNidCondition){
            el.setAttribute("opacity", "1");
        } else {
            el.setAttribute("opacity", "0.3");
        }
    }
    for(const el of svgAlign.childNodes){
        if(!el.id) continue;
        const split = splitId(el.id);
        const noNidCondition = noNid && split.gid != clickedGene && mvClicked;
        if(split.nid.some(n => nidString.includes(n)) && !noNidCondition){
            el.setAttribute("opacity", "1");
        } else {
            el.setAttribute("opacity", "0.3");
        }
    }
    // select alignment Table
    const alignmentTableBody = document.querySelector('#alignmentTable tbody');
    [...alignmentTableBody['rows']].forEach(r => {
        const rid = r.cells[6].textContent;
        const rgene = r.cells[0].textContent;
        const noNidCondition = noNid && rgene != clickedGene && mvClicked;
        if (nidString.includes(rid) && !noNidCondition){
            r.style.border = "2px solid #9EC37B";
            r.style.background = '#ddfcdb';
        } else {
            r.style.cssText = "";
        }
    });

    if (document.title === 'Nerpa MS Report') {
        selectCandidateMonomers(nidString);
        return;
    }
    if (network === undefined) return;

    if(hasInvalidIdx) {
        nidString = nidInt.filter(nid => !Number.isNaN(nid)).map(String);
    } 
    if(nidString.length === 0){
        // select graph
        network.selectNodes([]);  
        increaseTranparency(nidInt);
    } else {
        // select graph
        network.selectNodes(nidString);  
        increaseTranparency(nidString);
    }
    // select molecule only if nerpa Report, in Nerpa-MS is no connection between graph and molecule
    if(document.title === 'Nerpa Report'){
        selectMol(nidString);
    }
    
}