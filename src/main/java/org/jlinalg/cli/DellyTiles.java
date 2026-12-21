/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Paired breakpoint recurrence for Kim et al., Figure 3. Input rows represent curated events. */
final class DellyTiles {
    static final String HELP = """
            delly p042-tiles (--input EVENTS.tsv | --counts TILES.tsv) --out NEW
                Count paired GRCh38 breakpoints using tumor_id CHROM1 POS1 CHROM2 POS2.
                Use one-based chr1..chr22, chrX, chrY. Exact 5 Mb tile ends are excluded as in Figure 3.
                Or render an existing CHROM1 START1 END1 CHROM2 START2 END2 n table.
                Read WARNINGS.md. SKIP3 means restore files. FAIL2 means correct the input and retry.
                See docs/literature/delly/PAIRED-TILES.md.
            """;
    private static final String[] EVENTS = {"tumor_id","CHROM1","POS1","CHROM2","POS2"};
    private static final String[] HEADER = {"CHROM1","START1","END1","CHROM2","START2","END2","n"};
    private static final int WIDTH = 5_000_000;
    private static final List<Tile> GRID;
    private static final Map<String,Integer> FIRST = new HashMap<>();

    record Tile(int index, String chrom, int start, int end) {
        String label() { return chrom + ":" + start + "-" + end; }
    }
    static {
        var grid = new ArrayList<Tile>();
        for (int c = 1; c <= 24; c++) {
            String chrom = c == 23 ? "chrX" : c == 24 ? "chrY" : "chr" + c;
            int length = SequenzaFocal.hg38Length(c);
            FIRST.put(chrom,grid.size());
            for (int start = 1; start <= length; start += WIDTH)
                grid.add(new Tile(grid.size(),chrom,start,Math.min(start + WIDTH - 1,length)));
        }
        GRID = List.copyOf(grid);
    }

    private DellyTiles() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("input","counts","out"));
            return VariantScoreAnalysis.execute("delly","p042-tiles",opts,out,err,
                    (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See delly p042-tiles --help.");
            return 2;
        }
    }

    private static int number(CSVRecord row, String name) throws IOException {
        String value = row.get(name);
        try {
            if (value.isEmpty() || !value.chars().allMatch(c -> c >= '0' && c <= '9'))
                throw new NumberFormatException();
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw new IOException("Expected a nonnegative integer for " + name + " at record " + row.getRecordNumber());
        }
    }

    private static Tile locate(String chrom, int pos, long row) throws IOException {
        Integer first = FIRST.get(chrom);
        if (first != null && pos > 0) {
            int i = first + (pos - 1) / WIDTH;
            if (i < GRID.size()) {
                Tile t = GRID.get(i);
                if (chrom.equals(t.chrom) && pos <= t.end) return t;
            }
        }
        throw new IOException("Check one-based GRCh38 chromosome and position at record " + row);
    }

    private static Tile interval(CSVRecord row, String side) throws IOException {
        int start = number(row,"START" + side);
        Tile t = locate(row.get("CHROM" + side),start,row.getRecordNumber());
        if (t.start != start || t.end != number(row,"END" + side))
            throw new IOException("Expected the full GRCh38 interval " + t.label() + " at record " + row.getRecordNumber());
        return t;
    }

    // Per tumor, bit 1 denotes grid order and bit 2 its reverse. Intratile events always set bit 1.
    private static final class Cell {
        final Map<String,Integer> seen = new HashMap<>();
        int n1, n2, both;
        long events;
        void observe(String tumor, boolean reverse) {
            events++;
            int bit = reverse ? 2 : 1;
            int prev = seen.getOrDefault(tumor,0);
            if ((prev & bit) != 0) return;
            if (reverse) n2++; else n1++;
            if (prev != 0) both++;
            seen.put(tumor,prev | bit);
        }
    }

    static int key(Tile x, Tile y) { return x.index * GRID.size() + y.index; }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean imported = opts.containsKey("counts");
        if (imported == opts.containsKey("input"))
            throw new IOException("Choose exactly one of --input for events or --counts for a tile table");
        var pin = input(opts,imported ? "counts" : "input");
        var cells = new HashMap<Integer,Cell>();
        var counts = new HashMap<Integer,Integer>();
        long records = 0, dropped = 0, endpoints = 0;
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var reader = FollowupSupport.textReader(pin.path());
             var parser = format.parse(reader);
             var excluded = output(dir,"excluded.tsv","record","POS1_at_END","POS2_at_END")) {
            var columns = parser.getHeaderNames();
            if (new HashSet<>(columns).size()!=columns.size() || columns.stream().anyMatch(String::isBlank)
                    || (imported ? !columns.equals(List.of(HEADER)) : !columns.containsAll(List.of(EVENTS))))
                throw new IOException("Check unique headers. Expected " + Arrays.toString(imported ? HEADER : EVENTS));
            for (var row : parser) {
                records++;
                if (!row.isConsistent()) throw new IOException("Wrong field count at record " + records);
                if (imported) {
                    Tile a = interval(row,"1"), b = interval(row,"2");
                    if (a.index > b.index || counts.putIfAbsent(key(a,b),number(row,"n")) != null)
                        throw new IOException("Use the upper triangle once per pair. Check record " + records);
                } else {
                    String id = row.get("tumor_id");
                    if (id.isBlank() || !id.equals(id.strip()) || id.equals("NA") || id.equals(".")
                            || id.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Missing or invalid tumor_id at record " + records);
                    int p = number(row,"POS1"), q = number(row,"POS2");
                    Tile a = locate(row.get("CHROM1"),p,records), b = locate(row.get("CHROM2"),q,records);
                    // Figure 3 uses pos < END even though the ranges themselves have inclusive bounds.
                    if (p == a.end || q == b.end) {
                        excluded.printRecord(records,p == a.end,q == b.end);
                        dropped++;
                        endpoints += (p == a.end ? 1 : 0) + (q == b.end ? 1 : 0);
                        continue;
                    }
                    boolean reverse = a.index > b.index;
                    int k = reverse ? key(b,a) : key(a,b);
                    cells.computeIfAbsent(k,unused -> new Cell()).observe(id,reverse);
                }
            }
        }
        if (records == 0) throw new IOException("No data rows in the input table");
        int expected = GRID.size() * (GRID.size() + 1) / 2;
        if (imported && counts.size() < expected)
            warnings.add("WARNING. Incomplete tile table. Unreported pairs are unknown. Supply all " + expected
                    + " rows for a complete map. Missing cells are shaded.");
        if (dropped > 0)
            warnings.add("WARNING. Figure 3 excludes " + dropped + " records with " + endpoints
                    + " endpoints exactly at tile ends. Review excluded.tsv. Coordinates were not shifted.");
        long overlap = 0;
        if (!imported) {
            try (var detail = output(dir,"orientation.tsv","CHROM1","START1","END1","CHROM2","START2","END2",
                    "n","n1","n2","unique_tumors","both_directions","events")) {
                for (int k : new TreeSet<>(cells.keySet())) {
                    Cell c = cells.get(k);
                    Tile x = GRID.get(k / GRID.size()), y = GRID.get(k % GRID.size());
                    // On the diagonal both R predicates are identical and the author takes their average.
                    int n = Math.addExact(c.n1,c.n2);
                    int n2 = x == y ? c.n1 : c.n2;
                    counts.put(k,n);
                    overlap += c.both;
                    detail.printRecord(x.chrom,x.start,x.end,y.chrom,y.start,y.end,n,c.n1,n2,c.seen.size(),c.both,c.events);
                }
            }
            if (overlap > 0)
                warnings.add("WARNING. " + overlap + " tumor and tile combinations have both directions. "
                        + "Figure 3 counts each twice. See unique_tumors in orientation.tsv for distinct counts.");
        }
        int positive = 0;
        try (var totals = Files.newBufferedWriter(dir.resolve("df_sv_tiles.tsv"))) {
            totals.write(String.join("\t",HEADER) + "\n");
            for (Tile x : GRID) {
                for (int j = x.index; j < GRID.size(); j++) {
                    Tile y = GRID.get(j);
                    Integer value = counts.get(key(x,y));
                    if (value == null && imported) continue;
                    int n = value == null ? 0 : value;
                    if (n > 0) positive++;
                    totals.write(x.chrom + "\t" + x.start + "\t" + x.end + "\t" + y.chrom + "\t"
                            + y.start + "\t" + y.end + "\t" + n + "\n");
                }
            }
        }
        if (positive == 0) warnings.add("WARNING. No positive tile pairs. Review exclusions and input coverage.");
        DellyTileMap.write(dir, GRID, counts, imported);
        pin.check();
        if (!FollowupSupport.hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during analysis");
        pin.check();
        manifest.put("source_sha256",pin.sha256());
        manifest.put("input_kind",imported ? "supplied tile counts" : "curated paired breakpoints");
        manifest.put("assembly","GRCh38");
        manifest.put("tile_width",WIDTH);
        manifest.put("tile_count",GRID.size());
        manifest.put("input_rows",records);
        manifest.put("output_pairs",imported ? counts.size() : expected);
        manifest.put("positive_pairs",positive);
        if (!imported) {
            manifest.put("excluded_records",dropped);
            manifest.put("excluded_endpoints",endpoints);
            manifest.put("tumor_pairs_in_both_directions",overlap);
        }
    }
}
