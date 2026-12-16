/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Cell-level summaries for P040 and R046. IDs are joined exactly, never by row number. */
final class AtlasCellsCli {
    private AtlasCellsCli() {}

    private static final String HELP = """
            atlas-cells summarize (--cells META --markers ROWS --exprs VALUES --hits EDGES | --sce RDS --rscript EXE) --out NEW
            atlas-cells trajectory (--cells META | --sce RDS --rscript EXE) --out NEW
            atlas-cells symbols --dge DGE (--mapping MAP | --rscript EXE) --out NEW
            atlas-cells volcano --counts TABLE --rscript EXE --out NEW
              Use tab-separated files with headers. RDS inputs must be trusted single-cell objects.
              summarize: cell/celltype_level2/AreaShape_Area, marker/marker_class,
                cell followed by marker columns, and directed from/to hits. Self and repeat hits count.
              trajectory: cell/study/organ_unified/disease. Use epithelial cells only.
              symbols: gene in the DGE table, ENSEMBL/SYMBOL in a complete AnnotationDbi export.
              volcano: Location/celltype/group1_counts/group2_counts/p. Supply positive raw p-values.
              Optional --timeout SECONDS for R operations. See docs/omics-integration.md.
              SKIP3. Restore the required files, R or Bioconductor packages.
              FAIL2. Correct inputs or resolve runtime errors and retry with a new --out.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = new HashSet<>(Set.of("out","rscript","timeout"));
            allowed.addAll(switch (args[0]) {
                case "summarize" -> Set.of("cells","markers","exprs","hits","sce");
                case "trajectory" -> Set.of("cells","sce");
                case "symbols" -> Set.of("dge","mapping");
                case "volcano" -> Set.of("counts");
                default -> throw new IllegalArgumentException("Unknown operation");
            });
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("atlas-cells",args[0],opts,out,err,
                    (dir,m,w) -> execute(args[0],opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See atlas-cells --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> options, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        var args = new HashMap<>(options);
        var pins = new ArrayList<Pin>();
        var scratch = Files.createDirectory(dir.resolve("inputs"));
        var paths = new HashMap<String,Path>();
        boolean sce = args.containsKey("sce");
        boolean mapped = args.containsKey("mapping");
        boolean upstream = sce || op.equals("volcano") || (op.equals("symbols") && !mapped);
        if (!upstream && (args.containsKey("rscript") || args.containsKey("timeout")))
            throw new IOException("Do not combine native TSV input with R options");
        if (sce && !Collections.disjoint(args.keySet(),Set.of("cells","hits","exprs","markers")))
            throw new IOException("Choose either a trusted SCE object or TSV input");
        for (String name : args.keySet()) {
            if (Set.of("out","timeout","rscript").contains(name)) continue;
            Pin pin = input(args,name);
            manifest.put(name+"_sha256",pin.sha256());
            pins.add(pin);
            paths.put(name,pin.path());
        }
        if (sce) {
            AtlasCellsR.run(op,args,dir,scratch,paths.get("sce"),manifest,warnings);
            for (String name : List.of("cells","hits","exprs","markers"))
                paths.put(name,scratch.resolve(name+".tsv"));
        }
        switch (op) {
            case "summarize" -> summarize(paths,dir,manifest,warnings);
            case "trajectory" -> trajectory(need(paths,"cells"),dir,manifest,warnings);
            case "symbols" -> AtlasCellsR.symbols(need(paths,"dge"),paths.get("mapping"),args,dir,scratch,manifest,warnings);
            case "volcano" -> AtlasCellsR.volcano(need(paths,"counts"),args,dir,scratch,manifest,warnings);
            default -> throw new AssertionError(op);
        }
        for (Pin pin : pins) pin.check();
        FollowupSupport.removeTree(scratch);
    }

    private static Path need(Map<String,Path> paths,String key) throws IOException {
        if (!paths.containsKey(key)) throw new IOException("Supply --" + key);
        return paths.get(key);
    }

    private static final class Group {
        final double[] sums;
        int count;
        long edges;
        double area;
        Group(int size) { sums = new double[size]; }
    }

    private static final class Cell {
        final String label;
        final double area;
        long hits;
        boolean seen;
        Cell(String label,double area) { this.label=label; this.area=area; }
    }

    private static void summarize(Map<String,Path> paths, Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
        var cells = new LinkedHashMap<String,Cell>();
        try (var t = open(need(paths,"cells"),"cell","celltype_level2","AreaShape_Area")) {
            for (var r : t) {
                String id = field(r,"cell");
                var cell = new Cell(field(r,"celltype_level2"),number(field(r,"AreaShape_Area"),"area"));
                if (cell.area<0 || cells.putIfAbsent(id,cell)!=null) throw new IOException("Invalid area or duplicate cell " + id);
            }
        }
        if (cells.isEmpty()) throw new IOException("Empty cell table");
        var markers = new LinkedHashSet<String>();
        var selected = new ArrayList<String>();
        try (var t = open(need(paths,"markers"),"marker","marker_class")) {
            for (var r : t) {
                String id = field(r,"marker");
                if (id.equals("cell") || !markers.add(id)) throw new IOException("Duplicate or reserved marker " + id);
                if (field(r,"marker_class").equals("type")) selected.add(id);
            }
        }
        if (selected.isEmpty()) throw new IOException("No type markers selected");
        long hits = 0;
        try (var t = open(need(paths,"hits"),"from","to")) {
            for (var r : t) {
                Cell from = cells.get(field(r,"from"));
                if (from==null || !cells.containsKey(field(r,"to"))) throw new IOException("Unknown cell at hit " + r.getRecordNumber());
                from.hits++;
                hits++;
            }
        }
        if (hits==0) warnings.add("WARNING. Empty neighborhood. Every cell has zero outgoing hits.");
        var groups = new TreeMap<String,Group>();
        try (var t = open(need(paths,"exprs"),"cell")) {
            if (t.getHeaderNames().size()!=markers.size()+1 || !t.getHeaderNames().containsAll(markers))
                throw new IOException("Supply one expression column per marker and a cell ID");
            for (var row : t) {
                String id = field(row,"cell");
                Cell c = cells.get(id);
                if (c==null || c.seen) throw new IOException("Unknown or repeated expression cell " + id);
                c.seen = true;
                Group g = groups.computeIfAbsent(c.label,k -> new Group(selected.size()));
                g.area += c.area;
                g.count++;
                g.edges += c.hits;
                for (int j=0;j<selected.size();j++) {
                    String key = selected.get(j);
                    g.sums[j] += number(field(row,key),key);
                    if (!Double.isFinite(g.sums[j])) throw new IOException("Expression overflow for " + key);
                }
                if (!Double.isFinite(g.area)) throw new IOException("Area sum overflow");
            }
        }
        try (var degree = output(dir,"degree.tsv","cell","celltype_level2","n_neighbors");
             var spatial = output(dir,"spatial.tsv","celltype_level2","cells","AreaShape_Area","n_neighbors");
             var exprs = output(dir,"means.tsv","celltype_level2","marker","exprs")) {
            for (var item : cells.entrySet()) {
                Cell c = item.getValue();
                if (!c.seen) throw new IOException("Missing expression for cell " + item.getKey());
                degree.printRecord(item.getKey(),c.label,c.hits);
            }
            for (var item : groups.entrySet()) {
                Group g = item.getValue();
                spatial.printRecord(item.getKey(),g.count,g.area/g.count,(double)g.edges/g.count);
                for (int j=0;j<selected.size();j++)
                    exprs.printRecord(item.getKey(),selected.get(j),g.sums[j]/g.count);
            }
        }
        m.put("type_markers",selected.size());
        m.put("cells",cells.size());
        m.put("directed_hits",hits);
    }

    private static void trajectory(Path meta, Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
        var ids = new HashSet<String>();
        var studies = Set.of("Elmentaite2021","Martin2019","Kong2023");
        var cases = Set.of("pediatric_IBD","crohns_disease");
        var counts = new LinkedHashMap<String,Integer>();
        for (String name : List.of("ileum_cd","ileum_control","duodenum_control")) counts.put(name,0);
        try (var t = open(meta,"cell","study","organ_unified","disease");
             var table = output(dir,"barcodes.tsv","cell","cohort","study","organ_unified","disease")) {
            for (var row : t) {
                String id = field(row,"cell");
                if (!ids.add(id)) throw new IOException("Repeated barcode " + id);
                String organ = field(row,"organ_unified"), disease = field(row,"disease"), study = field(row,"study");
                String group;
                if (organ.equals("ileum") && cases.contains(disease) && studies.contains(study)) group = "ileum_cd";
                else if (disease.equals("control") && (organ.equals("ileum") || organ.equals("duodenum")))
                    group = organ+"_control";
                else continue;
                table.printRecord(id,group,study,organ,disease);
                counts.merge(group,1,Integer::sum);
            }
        }
        int n = counts.values().stream().mapToInt(Integer::intValue).sum();
        if (n==0) throw new IOException("No eligible cells. Check organ, disease and study labels");
        for (var e : counts.entrySet()) if (e.getValue()==0)
            warnings.add("WARNING. No cells in " + e.getKey() + ". Check input coverage before comparing cohorts.");
        m.put("eligible",counts);
        m.put("excluded",ids.size()-n);
    }
}
