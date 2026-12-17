/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** mastR 1.8.0 pseudo_samples for raw human single-cell count matrices. */
final class MastrCli {
    private MastrCli() {}
    private static final String HELP = """
            mastr pseudobulk --cells CELLS.tsv (--counts WIDE.tsv | --matrix X.mtx --genes GENES.tsv)
                [--min-cells 51] [--max-cells N --seed S] [--fun sum|mean] [--scale X] --out NEW
              CELLS starts with cell, followed by the grouping columns in R interaction order.
              WIDE starts with gene, followed by cell IDs in CELLS order. Use integers or NA.
              Sparse input uses a sorted genes-by-cells integer Matrix Market file and a gene column.
              Default minimum implements the paper's >50 rule. No random splitting without a maximum.
              SKIP3. Restore a missing file. FAIL2. Check order, counts, labels and sample sizes.
              See docs/literature/mastr.md for filtering, missing values and R compatibility.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("pseudobulk")) throw new IllegalArgumentException("Choose pseudobulk");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("cells","counts","matrix","genes","min-cells","max-cells","seed","fun","scale","out"));
            return VariantScoreAnalysis.execute("mastr",args[0],options,out,err,(dir,m,w) -> {
                boolean sparse = options.containsKey("matrix");
                if (sparse == options.containsKey("counts") || sparse != options.containsKey("genes"))
                    throw new IOException("Choose --counts or the pair --matrix and --genes");
                var settings = new Settings(options);
                int min = FollowupSupport.integer(options,"min-cells",51,2,Integer.MAX_VALUE);
                int max = FollowupSupport.integer(options,"max-cells",Integer.MAX_VALUE,min,Integer.MAX_VALUE);
                if (options.containsKey("max-cells") != options.containsKey("seed"))
                    throw new IOException("Use --max-cells and --seed together");
                int seed = FollowupSupport.integer(options,"seed",0,Integer.MIN_VALUE+1,Integer.MAX_VALUE);
                m.put("min_cells",min);
                if (options.containsKey("seed")) {
                    m.put("max_cells",max);
                    m.put("seed",seed);
                    m.put("rng","R Mersenne-Twister / Rejection");
                }
                m.put("fun",settings.mean ? "mean" : "sum");
                if (settings.mean) m.put("scale",settings.scale);
                Pin cells = input(options,"cells"), counts = input(options,sparse ? "matrix" : "counts");
                m.put("cells_sha256",cells.sha256());
                m.put("counts_sha256",counts.sha256());
                var plan = new Plan(cells.path(),min,max,seed);
                plan.write(dir,m,w);
                if (sparse) {
                    Pin genes = input(options,"genes");
                    m.put("genes_sha256",genes.sha256());
                    plan.sparse(counts.path(),genes.path(),dir,settings);
                    genes.check();
                } else plan.wide(counts.path(),dir,settings);
                cells.check();
                counts.check();
                m.put("genes",settings.genes);
                m.put("missing_values",settings.missing);
                if (settings.missing > 0) w.add("Skipped " + settings.missing + " NA inputs. All-missing sums are zero and all-missing means are NaN.");
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See mastr --help.");
            return 2;
        }
    }

    private record Profile(String name, List<String> group, int cells) {}
    // With C collation, R split(data.frame) varies the first grouping factor fastest.
    private static int compare(List<String> a, List<String> b) {
        for (int i=a.size()-1; i>=0; i--) {
            int c = a.get(i).compareTo(b.get(i));
            if (c!=0) return c;
        }
        return 0;
    }

    private static final class Plan {
        final List<String> ids = new ArrayList<>();
        final List<String> columns;
        final List<Profile> samples = new ArrayList<>();
        final int[] owner, position;

        Plan(Path path, int min, int max, int seed) throws IOException {
            var groups = new TreeMap<List<String>,List<Integer>>(MastrCli::compare);
            var unique = new HashSet<String>();
            try (var table = open(path,"cell")) {
                var header = table.getHeaderNames();
                if (!header.get(0).equals("cell") || header.size()<2)
                    throw new IOException("Start CELLS with cell and at least one grouping column");
                columns = List.copyOf(header.subList(1,header.size()));
                if (columns.contains("pseudobulk") || columns.contains("n_cells"))
                    throw new IOException("Reserve pseudobulk and n_cells for sample output");
                for (var row : table) {
                    String cell = field(row,"cell");
                    if (cell.equals("NA") || !unique.add(cell)) throw new IOException("Missing or duplicate cell at row " + row.getRecordNumber());
                    var key = new ArrayList<String>(columns.size());
                    for (String name : columns) {
                        String value = field(row,name);
                        if (value.equals("NA") || value.codePoints().anyMatch(c -> c>127))
                            throw new IOException("Supply complete ASCII group labels for R C collation at row " + row.getRecordNumber());
                        key.add(value);
                    }
                    groups.computeIfAbsent(key,k -> new ArrayList<>()).add(ids.size());
                    ids.add(cell);
                }
            }
            owner = new int[ids.size()];
            Arrays.fill(owner,-1);
            position = new int[ids.size()];
            var names = new HashSet<String>();
            var rng = new MrPressoRandom(seed,MrPressoRandom.Sampling.REJECTION);
            for (var entry : groups.entrySet()) {
                String key = String.join(".",entry.getKey());
                if (!names.add(key)) throw new IOException("Ambiguous dot-joined factor labels for " + key);
                int[] left = entry.getValue().stream().mapToInt(Integer::intValue).toArray();
                int n = left.length, index = 1;
                while (n>max) {
                    if (n>2_000_000) throw new IOException("For groups above two million cells, omit --max-cells and --seed");
                    int take = min==max ? min : (int)(min+(max-min)*rng.uniform());
                    // R's partial shuffle is discarded after each sample. setdiff keeps the
                    // original order of unselected cells for the next iteration.
                    int[] drawn = rng.sampleWithoutReplacement(n,take);
                    for (int i=0; i<take; i++) assign(left[drawn[i]],i);
                    samples.add(new Profile(key+"_"+index++,entry.getKey(),take));
                    int next = 0;
                    for (int i=0; i<n; i++) if (owner[left[i]] < 0) left[next++] = left[i];
                    n = next;
                }
                if (n>=min) {
                    for (int i=0; i<n; i++) assign(left[i],i);
                    samples.add(new Profile(key+"_"+index,entry.getKey(),n));
                }
            }
            if (samples.size()<2) throw new IOException("Need at least two retained pseudobulks. Check grouping and minimum size");
        }

        private void assign(int row, int i) {
            owner[row] = samples.size();
            position[row] = i+1;
        }

        void write(Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
            var header = new ArrayList<>(List.of("pseudobulk","n_cells"));
            header.addAll(columns);
            try (var table = output(dir,"samples.tsv",header.toArray(String[]::new))) {
                for (var s : samples) {
                    var values = new ArrayList<>(List.of(s.name,String.valueOf(s.cells)));
                    values.addAll(s.group);
                    table.printRecord(values.toArray());
                }
            }
            int dropped = 0;
            try (var table = output(dir,"membership.tsv","cell","pseudobulk","position","status")) {
                for (int i=0; i<owner.length; i++) {
                    if (owner[i]<0) {
                        dropped++;
                        table.printRecord(ids.get(i),"","","below_minimum");
                    } else table.printRecord(ids.get(i),samples.get(owner[i]).name,position[i],"retained");
                }
            }
            m.put("cells",ids.size());
            m.put("excluded_cells",dropped);
            m.put("pseudobulks",samples.size());
            if (dropped>0) warnings.add("Excluded " + dropped + " cells in groups or remainders below the minimum. See membership.tsv.");
        }

        private VariantScoreAnalysis.TableWriter matrix(Path dir) throws IOException {
            var header = new ArrayList<String>();
            header.add("gene");
            for (Profile s : samples) header.add(s.name);
            return output(dir,"pseudobulk.tsv",header.toArray(String[]::new));
        }

        void wide(Path path, Path dir, Settings settings) throws IOException {
            var genes = new HashSet<String>();
            try (var data = open(path,"gene"); var out = matrix(dir)) {
                var columns = data.getHeaderNames();
                if (!columns.get(0).equals("gene") || !columns.subList(1,columns.size()).equals(ids))
                    throw new IOException("Match count columns to CELLS in exact order after gene");
                for (var row : data) {
                    String gene = field(row,"gene");
                    if (gene.equals("NA") || !genes.add(gene))
                        throw new IOException("Missing or duplicate gene at row " + row.getRecordNumber());
                    long[] sums = new long[samples.size()];
                    int[] missing = new int[samples.size()];
                    for (int i=0; i<owner.length; i++) {
                        String x = row.get(i+1);
                        if (x.equals("NA")) {
                            settings.missing++;
                            if (owner[i]>=0) missing[owner[i]]++;
                        } else {
                            long count = count(x);
                            if (owner[i]>=0) sums[owner[i]] = add(sums[owner[i]],count);
                        }
                    }
                    emit(gene,sums,missing,out,settings);
                }
            }
            if (settings.genes<2) throw new IOException("Supply at least two genes for the mastR matrix method");
        }

        void sparse(Path path, Path geneFile, Path dir, Settings settings) throws IOException {
            var genes = new LinkedHashSet<String>();
            try (var table = open(geneFile,"gene")) {
                for (var row : table) {
                    String name = field(row,"gene");
                    if (name.equals("NA") || !genes.add(name))
                        throw new IOException("Missing or duplicate gene at row " + row.getRecordNumber());
                }
            }
            if (genes.size()<2) throw new IOException("Supply at least two gene identifiers");
            try (var in = FollowupSupport.textReader(path); var out = matrix(dir)) {
                String header = in.readLine();
                if (header==null || !header.strip().matches("(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+integer\\s+general"))
                    throw new IOException("Provide a Matrix Market coordinate integer general file");
                String line;
                do { line=in.readLine(); } while (line!=null && line.startsWith("%"));
                String[] dims = triple(line);
                int rows = genes.size(), n = samples.size();
                long entries = Long.parseLong(dims[2]);
                if (positive(dims[0],"rows")!=rows || positive(dims[1],"columns")!=owner.length
                        || entries<0 || entries>(long)rows*owner.length)
                    throw new IOException("Matrix dimensions must match GENES and CELLS");
                Runtime vm = Runtime.getRuntime();
                long available = vm.maxMemory() - vm.totalMemory() + vm.freeMemory();
                if ((8L*n+32)*rows > available*.70)
                    throw new IOException("Increase Java heap with -Xmx for gene-by-pseudobulk sums");
                long[][] sums = new long[rows][n];
                boolean byGene = true, byCell = true;
                int prevGene = -1, prevCell = -1;
                for (long i=0; i<entries; i++) {
                    String[] parts = triple(in.readLine());
                    int g = positive(parts[0],"gene coordinate")-1, c = positive(parts[1],"cell coordinate")-1;
                    if (g>=rows || c>=owner.length) throw new IOException("Coordinate exceeds matrix bounds");
                    byGene &= g>prevGene || (g==prevGene && c>prevCell);
                    byCell &= c>prevCell || (c==prevCell && g>prevGene);
                    if (!byGene && !byCell) throw new IOException("Sort by row then column or column then row and remove duplicate coordinates");
                    prevGene = g;
                    prevCell = c;
                    long value = count(parts[2]);
                    if (owner[c]>=0) sums[g][owner[c]] = add(sums[g][owner[c]],value);
                }
                while ((line=in.readLine())!=null) if (!line.isBlank()) throw new IOException("Extra matrix entries");
                int i = 0;
                for (String gene : genes) emit(gene,sums[i++],null,out,settings);
            }
        }

        private void emit(String gene, long[] sums, int[] missing, VariantScoreAnalysis.TableWriter out,
                          Settings settings) throws IOException {
            Object[] fields = new Object[samples.size()+1];
            fields[0] = gene;
            for (int i=0; i<sums.length; i++) {
                if (!settings.mean) fields[i+1] = sums[i];
                else {
                    int observed = samples.get(i).cells - (missing==null ? 0 : missing[i]);
                    double v = sums[i]/(double)observed*settings.scale;
                    if (Double.isInfinite(v)) throw new IOException("Reduce --scale to avoid numeric overflow");
                    fields[i+1] = v;
                }
            }
            out.printRecord(fields);
            settings.genes++;
        }
    }

    private static final class Settings {
        final boolean mean;
        final double scale;
        int genes;
        long missing;
        Settings(Map<String,String> opts) throws IOException {
            String fun = opts.getOrDefault("fun","sum");
            if (!Set.of("mean","sum").contains(fun)) throw new IOException("Choose --fun sum or mean");
            mean = fun.equals("mean");
            if (!mean && opts.containsKey("scale")) throw new IOException("Supply --scale only with --fun mean");
            scale = number(opts.getOrDefault("scale","1"),"scale");
        }
    }

    private static final java.util.regex.Pattern SPACE = java.util.regex.Pattern.compile("\\s+");

    private static String[] triple(String line) throws IOException {
        if (line == null) throw new IOException("Unexpected end of matrix");
        String[] parts = SPACE.split(line.strip());
        if (parts.length!=3) throw new IOException("Expected three values in Matrix Market entry");
        return parts;
    }

    private static long count(String value) throws IOException {
        long x = Long.parseLong(value);
        if (x<0 || x>(1L<<53)) throw new IOException("Supply nonnegative integer counts up to 2^53");
        return x;
    }

    private static long add(long a, long b) throws IOException {
        if (a+b>(1L<<53)) throw new IOException("Count sum too large for exact R double representation");
        return a+b;
    }
}
