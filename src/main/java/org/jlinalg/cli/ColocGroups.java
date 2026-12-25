/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.compress.archivers.tar.*;
import org.apache.commons.csv.*;
import org.jlinalg.cli.ColocGroupGraph.Node;
import static org.jlinalg.cli.PhmTables.field;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P234. Group published pairwise colocalizations without refitting the underlying signals. */
final class ColocGroups {
    static final String HELP = """
        coloc-signals groups --gwas GWAS --pairs PAIRS [--susie SETS] --out NEW
          Use the P234 gwas_colocalizations.tar.gz and pair_colocalizations.tar.gz archives.
          Include susie.tar.gz for separate QTL groups with singletons and variant lists.
          For single-tissue TSV files (plain or .gz), add --tissue NAME.
          --h4 0.75 --inclusive false   Default strict PP.H4 > 0.75 matches the authors' code.
          Read groups.tsv separately from direct.tsv. A connected path need not be a direct hit.
          See docs/literature/colocgroups/README.md for schemas, aggregation keys and Figure 2 differences.
          SKIP3 restore missing input. FAIL2 resolve the reported row or archive problem and retry in a new directory.
        """;

    private enum Input {
        GWAS("gwas_colocalizations","gwas_id gwas_cs_idx gwas_hit phenotype_id qtl_cs_idx PP.H4"),
        PAIRS("pair_colocalizations","phenotype_1_id cs_idx1 phenotype_2_id cs_idx2 PP.H4"),
        SUSIE("susie","cluster_id qtl_type phenotype_id variant_id cs_id pip");
        final String folder;
        final List<String> columns;
        Input(String folder, String header) {
            this.folder = folder;
            columns = List.of(header.split(" "));
        }
    }

    private final Map<String,ColocGroupGraph> tissues = new TreeMap<>();
    private final ColocGroupHits hits;
    private final boolean withVariants;
    private final double cutoff;
    private long atCutoff, inconsistentMass;

    private ColocGroups(boolean withVariants, double cutoff, boolean inclusive) {
        this.withVariants = withVariants;
        this.cutoff = cutoff;
        hits = new ColocGroupHits(cutoff,inclusive);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("-h","--help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var flags = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(flags,Set.of("gwas","pairs","susie","tissue","h4","inclusive","out"));
            return VariantScoreAnalysis.execute("coloc-signals","groups",opts,out,err,(dir,manifest,warnings) -> {
                double cutoff = probability(opts.getOrDefault("h4","0.75"),"--h4");
                boolean inclusive = PhmTables.flag(opts,"inclusive",false);
                manifest.put("edge_rule","PP.H4 " + (inclusive ? ">= " : "> ") + cutoff);
                var job = new ColocGroups(opts.containsKey("susie"),cutoff,inclusive);
                job.process(opts,dir,manifest,warnings);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See coloc-signals groups --help.");
            return 2;
        }
    }

    private void process(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                         List<String> warnings) throws IOException {
        String tissue = opts.get("tissue");
        var pins = new EnumMap<Input,Impute5Original.Pin>(Input.class);
        for (Input type : Input.values()) {
            if (type == Input.SUSIE && !withVariants) continue;
            var pin = PhmTables.input(opts,type.name().toLowerCase(Locale.ROOT));
            if (pin.path().toString().endsWith(".tar.gz") != (tissue == null))
                throw new IOException("Use --tissue for single-tissue TSVs or omit it for matched .tar.gz archives");
            pins.put(type,pin);
        }
        if (withVariants) load(Input.SUSIE,pins.get(Input.SUSIE).path(),tissue);
        load(Input.GWAS,pins.get(Input.GWAS).path(),tissue);
        load(Input.PAIRS,pins.get(Input.PAIRS).path(),tissue);
        try (var joint = output(dir,"groups.tsv","tissue","signal_id","cluster_id","num_gwas_coloc",
                       "num_e_coloc","num_pc_coloc");
             var qtl = withVariants ? output(dir,"qtl-groups.tsv","tissue","signal_id","cluster_id",
                       "num_e_coloc","num_pc_coloc","lead_var_set","var_set") : null;
             var audit = output(dir,"audit.tsv","tissue","gwas_rows","gwas_pass","pair_rows","pair_pass",
                       "groups","susie_rows","credible_sets","qtl_groups","tied_leads")) {
            for (var graph : tissues.values()) graph.write(joint,qtl,audit);
        }
        hits.write(dir);
        for (var pin : pins.entrySet()) {
            pin.getValue().check();
            manifest.put(pin.getKey().name().toLowerCase(Locale.ROOT) + "_sha256",pin.getValue().sha256());
        }
        diagnostics(manifest,warnings);
    }

    private void diagnostics(Map<String,Object> manifest, List<String> warnings) {
        manifest.put("tissues",List.copyOf(tissues.keySet()));
        manifest.put("at_cutoff",atCutoff);
        manifest.put("inconsistent_mass",inconsistentMass);
        if (atCutoff > 0) warnings.add(atCutoff + " rows equal the cutoff. Check edge_rule in manifest.yaml.");
        if (inconsistentMass > 0) warnings.add(inconsistentMass + " rows have missing or inconsistent H0-H4 totals "
                + "(tolerance 1e-6). Grouping uses the supplied PP.H4 alone. Review the original results "
                + "before interpreting probabilities. No normalization was applied.");
        if (tissues.values().stream().noneMatch(g -> g.acceptedPairs + g.acceptedComparisons > 0))
            warnings.add("No edge passed the H4 criterion. Check the input tables and threshold.");
    }

    @FunctionalInterface
    interface VariantConsumer {
        void add(String tissue, Node set, String variant, double pip) throws IOException;
    }

    private VariantConsumer onVariant;

    // The QTL-only graph includes singletons. No GWAS edge may connect two of its components.
    static Map<String,Collection<List<Node>>> qtlOnly(Path sets, Path pairs, String tissue,
            VariantConsumer consumer, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var job = new ColocGroups(true,0.75,false);
        job.onVariant = consumer;
        job.load(Input.SUSIE,sets,tissue);
        job.load(Input.PAIRS,pairs,tissue);
        job.diagnostics(manifest,warnings);
        var result = new TreeMap<String,Collection<List<Node>>>();
        job.tissues.forEach((name,graph) -> result.put(name,graph.qtlComponents()));
        return result;
    }

    private void load(Input type, Path file, String tissue) throws IOException {
        Set<String> found = new HashSet<>();
        if (tissue != null) {
            try (var reader = FollowupSupport.textReader(file)) {
                read(type,tissue,reader,found);
            }
        } else {
            try (var gzip = new GZIPInputStream(Files.newInputStream(file));
                 var archive = new TarArchiveInputStream(gzip)) {
                String prefix = type.folder + "/", suffix = "." + type.folder + ".txt";
                for (TarArchiveEntry entry; (entry = archive.getNextEntry()) != null;) {
                    String path = entry.getName();
                    if (!entry.isCheckSumOK()) throw new IOException("Invalid archive checksum for " + path);
                    if (entry.isDirectory()) continue;
                    if (!entry.isFile() || entry.isLink() || entry.isSymbolicLink() || !path.startsWith(prefix)
                            || !path.endsWith(suffix) || path.length() <= prefix.length()+suffix.length())
                        throw new IOException("Unexpected " + type + " archive member " + path);
                    String name = path.substring(prefix.length(),path.length()-suffix.length());
                    // Each reader sees only the current entry. No member is extracted to the filesystem.
                    InputStream current = new FilterInputStream(archive) {
                        @Override public void close() { /* the outer try owns the archive */ }
                    };
                    read(type,name,new BufferedReader(new InputStreamReader(current,StandardCharsets.UTF_8)),found);
                }
                gzip.transferTo(OutputStream.nullOutputStream()); // consume the gzip trailer and verify CRC
            }
        }
        if (found.isEmpty() || !tissues.keySet().equals(found))
            throw new IOException("Supply matching nonempty tissue lists. Check " + file);
    }

    private void read(Input type, String name, Reader input, Set<String> found) throws IOException {
        if (!name.matches("[A-Za-z0-9][A-Za-z0-9_.-]*") || !found.add(name))
            throw new IOException("Invalid or duplicate tissue " + name);
        boolean first = withVariants ? type == Input.SUSIE : type == Input.GWAS;
        if (!first && !tissues.containsKey(name)) throw new IOException("Unmatched tissue " + name);
        var graph = tissues.computeIfAbsent(name,n -> new ColocGroupGraph(n,withVariants));
        try (var rows = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(input)) {
            var names = rows.getHeaderNames();
            if (!names.containsAll(type.columns) || names.contains("") || names.size() != new HashSet<>(names).size())
                throw new IOException("Check " + name + " for unique headers including " + type.columns);
            boolean checkMass = names.containsAll(List.of("PP.H0","PP.H1","PP.H2","PP.H3"));
            for (var row : rows) {
                try {
                    if (row.isMapped("tissue") && !name.equals(field(row,"tissue")))
                        throw new IOException("Unexpected tissue in input");
                    if (type == Input.SUSIE) {
                        Node n = qtl(row,"phenotype_id","cs_id");
                        String expected = n.kind() == ColocGroupGraph.Kind.E ? "eqtl" : "pcqtl";
                        if (!field(row,"cluster_id").equals(n.cluster()) || !field(row,"qtl_type").equals(expected))
                            throw new IOException("Phenotype, cluster and QTL type disagree");
                        String variant = field(row,"variant_id");
                        double pip = probability(field(row,"pip"),"pip");
                        graph.variant(n,variant,pip);
                        if (onVariant != null) onVariant.add(name,n,variant,pip);
                    } else {
                        double h4 = probability(field(row,"PP.H4"),"PP.H4");
                        if (h4 == cutoff) atCutoff++;
                        if (checkMass && !consistent(row,h4)) inconsistentMass++;
                        if (type == Input.PAIRS) {
                            graph.pair(qtl(row,"phenotype_1_id","cs_idx1"),qtl(row,"phenotype_2_id","cs_idx2"),
                                    hits.passes(h4));
                        } else {
                            Node n = qtl(row,"phenotype_id","qtl_cs_idx");
                            String study = field(row,"gwas_id");
                            int index = index(row,"gwas_cs_idx");
                            graph.comparison(Node.gwas(study,n.cluster(),index),n,hits.passes(h4));
                            hits.add(name,study,n.cluster(),index,field(row,"gwas_hit"),
                                    n.kind() == ColocGroupGraph.Kind.E,h4);
                        }
                    }
                } catch (IOException e) {
                    throw new IOException(type + " " + name + " record " + row.getRecordNumber()
                            + ". " + e.getMessage(),e);
                }
            }
        }
    }

    private static boolean consistent(CSVRecord row, double h4) {
        try {
            double sum = h4;
            for (String key : List.of("PP.H0","PP.H1","PP.H2","PP.H3"))
                sum += probability(row.get(key),key);
            return Math.abs(sum-1) <= 1e-6;
        } catch (IOException ex) { return false; }
    }

    private static double probability(String raw, String key) throws IOException {
        double x = PhmTables.number(raw,key);
        if (x < 0 || x > 1) throw new IOException("Use " + key + " between 0 and 1");
        return x;
    }

    private static Node qtl(CSVRecord row, String name, String index) throws IOException {
        return Node.qtl(field(row,name),index(row,index));
    }

    private static int index(CSVRecord row, String key) throws IOException {
        try {
            int value = new BigDecimal(field(row,key)).intValueExact();
            if (value > 0) return value;
        } catch (NumberFormatException | ArithmeticException ignored) {}
        throw new IOException("Use a positive integral credible-set index for " + key);
    }
}
