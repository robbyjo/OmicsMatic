// SPDX-License-Identifier: GPL-3.0-or-later
// Run with node check_import.cjs PATH_TO_CYTOSCAPE_CJS OUTPUT_DIR.
'use strict';

const fs = require('node:fs');
const path = require('node:path');
const { createHash } = require('node:crypto');
const { TextDecoder } = require('node:util');

// package/dist/cytoscape.cjs.js from the MIT-licensed cytoscape@3.33.1 npm release.
const VERSION = '3.33.1';
const SHA256 = 'e9155b3120e8a44bfebfc962e448961ece76fe43338930559c55a08fbf23ca90';

function check(ok, message) {
    if (!ok) throw new Error(message);
}

function read(file) {
    return new TextDecoder('utf-8', { fatal: true }).decode(fs.readFileSync(file));
}

// The P098 tables use literal tabs and have no multiline fields.
function table(dir, name, fields) {
    const lines = read(path.join(dir, name)).replace(/\r?\n$/, '').split(/\r?\n/);
    const names = fields.split(' ');
    check(lines.shift() === names.join('\t'), name + ' has an unexpected header');
    return lines.map((line, index) => {
        const row = line.split('\t').map(field => {
            if (!field.includes('"')) return field;
            check(/^"(?:[^"]|"")*"$/.test(field), name + ' has malformed TSV quoting');
            return field.slice(1, -1).replace(/""/g, '"');
        });
        check(row.length === names.length, name + ' has the wrong field count on line ' + (index + 2));
        return Object.fromEntries(names.map((key, i) => [key, row[i]]));
    });
}

function number(actual, expected, field) {
    // Use the same parsed decimal value even for extremely small adjusted probabilities.
    check(expected.trim() !== '' && Number.isFinite(actual) && actual === Number(expected),
        field + ' expected ' + expected + ', received ' + actual);
}

function importNetwork(cytoscape, dir) {
    const graph = JSON.parse(read(path.join(dir, 'network.cyjs')));
    const nodes = table(dir, 'nodes.tsv', 'id label cluster clusters adjusted_p genes degree diameter color x y');
    const edges = table(dir, 'edges.tsv', 'source target shared union jaccard width');
    check(nodes.length > 0, 'No terms in nodes.tsv');
    check(graph.layout?.name === 'preset' && graph.layout.fit === false, 'Expected a preset layout with fit disabled');
    check(Array.isArray(graph.style) && graph.style.length > 0, 'Missing visual style in network.cyjs');
    check(graph.elements?.nodes?.length === nodes.length && graph.elements?.edges?.length === edges.length,
        'Source element counts differ between network.cyjs and the tables');

    const cy = cytoscape({ ...graph, headless: true, styleEnabled: true });
    try {
        check(cy.nodes().length === nodes.length && cy.edges().length === edges.length,
            'Cytoscape.js dropped or added elements during import');
        const ids = new Set();
        for (const row of nodes) {
            const id = row.id;
            check(!ids.has(id), 'Repeated node in nodes.tsv ' + id);
            ids.add(id);
            const node = cy.getElementById(id);
            check(node.length === 1 && node.isNode(), 'Missing node ' + id);
            for (const key of ['label', 'clusters', 'color']) {
                check(node.data(key) === row[key], id + ' differs in ' + key);
            }
            for (const key of ['cluster', 'adjusted_p', 'genes', 'degree', 'diameter']) {
                number(node.data(key), row[key], id + ' ' + key);
            }
            number(node.degree(), row.degree, id + ' computed degree');
            number(node.position('x'), row.x, id + ' x');
            number(node.position('y'), row.y, id + ' y');
            number(node.width(), row.diameter, id + ' styled width');
            number(node.height(), row.diameter, id + ' styled height');
            check(/^#[0-9a-f]{6}$/i.test(row.color), id + ' has an invalid RGB color');
            const rgb = row.color.slice(1).match(/../g).map(pair => parseInt(pair, 16));
            check(node.style('background-color') === 'rgb(' + rgb.join(',') + ')',
                id + ' rendered color differs from ' + row.color);
        }

        const byPair = new Map();
        for (const edge of cy.edges()) {
            const key = edge.source().id() + '\t' + edge.target().id();
            check(!byPair.has(key), 'Duplicate imported edge ' + key);
            byPair.set(key, edge);
        }
        for (const row of edges) {
            const pair = row.source + '\t' + row.target;
            const edge = byPair.get(pair);
            check(edge && byPair.delete(pair), 'Missing or repeated edge ' + pair);
            for (const key of ['shared', 'union', 'jaccard', 'width']) {
                number(edge.data(key), row[key], pair + ' ' + key);
            }
            number(edge.numericStyle('width'), row.width, pair + ' styled width');
        }
        check(byPair.size === 0, 'Unexpected edges after import');
        return {
            status: 'PASS', version: cytoscape.version, sha256: SHA256,
            nodes: cy.nodes().length, edges: cy.edges().length,
            isolates: cy.nodes().filter(node => node.degree() === 0).length,
            components: cy.elements().components().length
        };
    } finally {
        cy.destroy();
    }
}

try {
    const [bundle, output] = process.argv.slice(2);
    check(process.argv.length === 4, 'Usage: node check_import.cjs PATH_TO_CYTOSCAPE_CJS OUTPUT_DIR');
    const file = fs.realpathSync(bundle);
    const digest = createHash('sha256').update(fs.readFileSync(file)).digest('hex');
    check(digest === SHA256, 'Bundle checksum mismatch. Use dist/cytoscape.cjs.js from cytoscape@' + VERSION);
    const cytoscape = require(file);
    check(cytoscape.version === VERSION, 'Expected Cytoscape.js ' + VERSION);
    console.log(JSON.stringify(importNetwork(cytoscape, output)));
} catch (error) {
    const missing = ['ENOENT', 'ENOTDIR', 'EACCES'].includes(error.code);
    const action = missing ? 'SKIP3. Restore the bundle and all three network files, then retry.'
        : 'FAIL2. Check the bundle version and regenerate the network in a new directory.';
    console.error(action, error.message);
    process.exitCode = missing ? 3 : 2;
}
