/* SPDX-License-Identifier: GPL-3.0-or-later
 * Run the pinned browser methods in Node. Only module wiring, file transport and the
 * two returned model constructors are supplied here. The driver checks each source digest.
 */
const fs = require("node:fs");
const vm = require("node:vm");
const path = require("node:path");
const [root, configuration, output] = process.argv.slice(2);
const cfg = JSON.parse(fs.readFileSync(configuration));
const read = name => fs.readFileSync(path.join(root, name), "utf8");
const ctx = {console, ArrayBuffer, DataView, Uint8Array, TextDecoder, fetch: globalThis.fetch};
ctx.self = ctx.window = ctx;
vm.createContext(ctx);
const run = code => vm.runInContext(code, ctx);
class ChromosomeInterval {
    constructor(chr, start, end) {
        if (start > end) throw new RangeError("Reversed interval");
        Object.assign(this, {chr, start, end});
    }
}
class GenomeInteraction {
    constructor(locus1, locus2, score) { Object.assign(this, {locus1, locus2, score}); }
}
Object.assign(ctx, {ChromosomeInterval, GenomeInteraction, DataSource: class {}, NormalizationMode: {NONE: "NONE"}});
function originalHic() {
    run(read("package/dist/hic-straw.min.js"));
    const closest = read("util.ts").match(/export function findClosestNumber\(arr: number\[\], num: number\) \{[\s\S]+?\n\}/)[0]
        .replace("export ", "").replace("arr: number[], num: number", "arr, num");
    run(closest);
    run(read("HicSource.js").replace(/^import .+;$/gm, "").replace("export class HicSource", "class HicSource"));
    const source = run("Object.create(HicSource.prototype)");
    const fd = fs.openSync(path.join(root, cfg.file), "r");
    source.straw = new ctx.HicStraw({file: {read: async (offset, size) => {
        const bytes = Buffer.alloc(size);
        const n = fs.readSync(fd, bytes, 0, size, offset);
        return bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + n);
    }}});
    return {source, fd};
}
async function hicRows() {
    const {source, fd} = originalHic();
    try {
        await source.straw.hicFile.init();
        source.metadata = await source.straw.getMetaData();
        source.normOptions = await source.straw.getNormalizationOptions();
        const inputs = cfg.regions, width = inputs.reduce((n,r) => n+r.end-r.start,0);
        const bin = source.getBinSize({binSize: cfg.size}, {getWidth: () => width});
        return await source.getInteractionsBetweenLoci(inputs[0], inputs[1] || inputs[0], bin, cfg.norm);
    } finally { fs.closeSync(fd); }
}
function installFormatter() {
    const format = read("LongRangeTrackConfig.ts").match(/    formatData\(data: BedRecord\[\]\) \{[\s\S]*?\n    \}/)[0]
        .replace("formatData(data: BedRecord[])", "function formatData(data)").replace("const interactions: any", "const interactions");
    run(format);
}

async function indexedRows() {
    const {createRequire} = require("node:module");
    const release = createRequire(path.join(cfg.frontend, "package.json"));
    const {LocalFile} = release("generic-filehandle");
    Object.assign(ctx, {WorkerRunnableSource: class {}, TabixIndexedFile: release("@gmod/tabix").TabixIndexedFile,
        RemoteFile: LocalFile, _: {flatten: arrays => arrays.flat()}});
    const ensure = read("util.ts").match(/export function ensureMaxListLength<T>\(list: T\[\], limit: number\): T\[\] \{[\s\S]*?\n\}/)[0]
        .replace("export function ensureMaxListLength<T>(list: T[], limit: number): T[]", "function ensureMaxListLength(list, limit)")
        .replace("const selectedItems: T[]", "const selectedItems");
    run(ensure);
    run(read("TabixSource.js").replace(/^import .+;$/gm, "").replace("export default TabixSource;", ""));
    const worker = new (run("TabixSource"))(cfg.file, cfg.index);
    const fields = await worker.getData(cfg.regions, 1, {});
    installFormatter();
    return run("formatData")(fields);
}

function longrangeRows() {
    run(read("binning.js").replace(/export function/g, "function"));
    run(read("BinIndexer.js").replace(/^import .+;$/gm, "").replace("export default BinIndexer;", ""));
    installFormatter();
    const fields = fs.readFileSync(path.join(root, cfg.file), "utf8").trimEnd().split("\n").map(l => l.split("\t"));
    const indexer = new (run("BinIndexer"))(fields, f => ({chr:f[0],start:+f[1],end:+f[2],3:f[3]}));
    indexer.init();
    const r = cfg.regions[0];
    return run("formatData")(indexer.get(r.chr, r.start, r.end));
}
(async () => {
    const rows = cfg.kind === "hic" ? await hicRows() : cfg.kind === "indexed" ? await indexedRows() : longrangeRows();
    const table = [["chrom1","start1","end1","chrom2","start2","end2","score"]];
    for (const r of rows) table.push([r.locus1.chr,r.locus1.start,r.locus1.end,r.locus2.chr,r.locus2.start,r.locus2.end,r.score]);
    fs.writeFileSync(output, table.map(row => row.join("\t")).join("\n") + "\n");
})().catch(e => {console.error(e); process.exitCode=1;});
