/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.special.Erf;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R038. Stratify previously annotated variants and summarize separately fitted variance components. */
final class HeritabilityPartitionCli {
    private HeritabilityPartitionCli() {}

    static final String HELP = """
            heritability-partition classify --input variants.tsv --out NEW
              [--nirvana calls.json.gz] [--targets targets.bed --flank 0]
              [--mixed error|coding|noncoding] [--ld median|supplied] [--minimum strict|inclusive]
              Use id, maf (fraction), ld_score (or ld_bin Low/High for supplied),
              in_wes 0/1 (or chr and position with BED) and consequence (or --nirvana via exact vid).
              Use precomputed annotations and LD. No sequence annotation or model fitting occurs.
            heritability-partition enrich --input estimates.tsv --counts counts.tsv --out NEW
              [--mode components|shares|reported] [--covariance covariance.tsv]
              Components use component and variance for all 24 strata. Shares use trait, scope
              (All/Rare/Common), group (Coding/NonCoding/Outside), share and optional se_share.
              Reported mode uses enrichment and optional se_enrichment in place of share and se_share.
              See docs/literature/heritability-partition.md for boundary and uncertainty conventions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean classify = switch (args[0]) {
                case "classify" -> true;
                case "enrich" -> false;
                default -> throw new IllegalArgumentException("Use classify or enrich");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),classify
                    ? Set.of("input","out","nirvana","targets","flank","mixed","ld","minimum")
                    : Set.of("input","out","counts","covariance","mode"));
            return VariantScoreAnalysis.execute("heritability-partition", args[0], o, out, err,
                    (dir, manifest, warnings) -> {
                        if (classify) classify(o,dir,manifest,warnings);
                        else enrich(o,dir,manifest,warnings);
                    });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See heritability-partition --help.");
            return 2;
        }
    }

    private static final Set<String> CODING = Set.of("missense","synonymous","splice_donor","frameshift",
            "inframe_deletion","splice_acceptor","inframe_insertion","stop_gained","stop_retained","start_lost",
            "stop_lost","start_retained","coding_sequence","incomplete_terminal_codon");
    private static final Set<String> NONCODING = Set.of("intergenic","upstream_gene","intron","5_prime_UTR",
            "splice_region","3_prime_UTR","downstream_gene","cryptic_splicing","non_coding_transcript_exon",
            "non_coding_transcript");
    private static final List<String> GROUPS = List.of("Coding","NonCoding","Outside");
    private static final List<String> SCOPES = List.of("All","Rare","Common");

    private static String option(Map<String,String> o, String name, String... allowed) throws IOException {
        String value = o.getOrDefault(name,allowed[0]);
        if (!List.of(allowed).contains(value)) throw new IOException("Choose --" + name + " " + String.join("|",allowed));
        return value;
    }

    // Consequences are read only for requested variant IDs. No allele strings are inferred.
    private static void join(Path path, Map<String,String> wanted) throws IOException {
        try (var reader = new JsonReader(FollowupSupport.textReader(path))) {
            reader.setStrictness(Strictness.STRICT);
            boolean positions = false;
            reader.beginObject();
            while (reader.hasNext()) {
                if (!reader.nextName().equals("positions")) {
                    reader.skipValue();
                    continue;
                }
                if (positions) throw new IOException("Duplicate positions array");
                positions = true;
                reader.beginArray();
                while (reader.hasNext()) {
                    JsonObject pos = JsonParser.parseReader(reader).getAsJsonObject();
                    if (!pos.has("variants")) continue;
                    for (JsonElement element : pos.getAsJsonArray("variants")) {
                        JsonObject variant = element.getAsJsonObject();
                        if (!variant.has("vid")) continue;
                        String vid = variant.get("vid").getAsString();
                        if (!wanted.containsKey(vid)) continue;
                        var terms = new TreeSet<String>();
                        if (variant.has("transcripts")) {
                            for (JsonElement tx : variant.getAsJsonArray("transcripts")) {
                                JsonObject t = tx.getAsJsonObject();
                                if (t.has("consequence")) for (JsonElement c : t.getAsJsonArray("consequence"))
                                    terms.add(c.getAsString());
                            }
                        }
                        if (wanted.put(vid,String.join(",",terms)) != null)
                            throw new IOException("Duplicate selected Nirvana vid " + vid);
                    }
                }
                reader.endArray();
            }
            reader.endObject();
            if (!positions || reader.peek() != JsonToken.END_DOCUMENT)
                throw new IOException("Expected a single Nirvana JSON object with positions");
        } catch (JsonParseException | IllegalStateException | UnsupportedOperationException e) {
            throw new IOException("Check Nirvana JSON positions, variants and transcript consequence arrays",e);
        }
    }

    // BED half-open intervals. Prefix maximum ends support nested intervals in logarithmic lookup time.
    private static Map<String,TreeMap<Long,Long>> targets(Path path, int flank) throws IOException {
        Map<String,TreeMap<Long,Long>> regions = new HashMap<>();
        try (var input = FollowupSupport.textReader(path)) {
            for (String line; (line=input.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                var f = line.split("\t",-1);
                if (f.length<3 || f[0].isBlank()) throw new IOException("Provide tab-separated BED3 targets");
                long start = Integer.parseInt(f[1]), end = Integer.parseInt(f[2]);
                if (start<0 || end<=start) throw new IOException("Check BED target bounds");
                regions.computeIfAbsent(f[0],k -> new TreeMap<>()).merge(Math.max(0,start-flank),end+flank,Math::max);
            }
        }
        if (regions.isEmpty()) throw new IOException("Provide a nonempty BED target list");
        for (var tree : regions.values()) {
            long end = 0;
            for (var e : tree.entrySet()) {
                end = Math.max(end,e.getValue());
                e.setValue(end);
            }
        }
        return regions;
    }

    private static boolean inside(Map<String,TreeMap<Long,Long>> regions, String chr, long position) throws IOException {
        var tree = regions.get(chr);
        if (tree == null) throw new IOException("No BED entries for " + chr + ". Check contig names and coverage");
        var e = tree.floorEntry(position-1);
        return e != null && position <= e.getValue();
    }

    private static String group(String terms, String mixed, int[] conflicts) throws IOException {
        boolean yes = false, no = false;
        for (String raw : terms.split(",",-1)) {
            String term = raw.strip().replaceFirst("_variant$","");
            if (CODING.contains(term)) yes = true;
            else if (NONCODING.contains(term)) no = true;
            else throw new IOException("Resolve unknown or missing inside-target consequence '" + raw + "' using ST9");
        }
        if (yes && no) {
            conflicts[0]++;
            if (mixed.equals("error")) throw new IOException("Mixed consequences. Resolve upstream or choose --mixed coding|noncoding");
            yes = mixed.equals("coding");
        }
        return yes ? "Coding" : "NonCoding";
    }

    private record Variant(String id, double maf, double score, String ld, boolean target) {}
    private record Bin(int maf, String ld, String group) {
        String id() { return "M" + maf + "_" + ld + "_" + group; }
        boolean in(String scope) { return scope.equals("All") || (maf<=2) == scope.equals("Rare"); }
    }
    private static final List<Bin> BINS = new ArrayList<>();
    static {
        for (int i=1;i<=4;i++) for (String ld : List.of("Low","High"))
            for (String group : GROUPS) BINS.add(new Bin(i,ld,group));
    }

    private static void classify(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Pin input = input(o,"input");
        Pin bed = o.containsKey("targets") ? input(o,"targets") : null;
        Pin json = o.containsKey("nirvana") ? input(o,"nirvana") : null;
        if (bed == null && o.containsKey("flank")) throw new IOException("Supply --targets with --flank");
        int flank = FollowupSupport.integer(o,"flank",0,0,Integer.MAX_VALUE);
        var regions = bed==null ? null : targets(bed.path(),flank);
        String mixed = option(o,"mixed","error","coding","noncoding");
        boolean supplied = option(o,"ld","median","supplied").equals("supplied");
        boolean strict = option(o,"minimum","strict","inclusive").equals("strict");
        var strata = List.of(new ArrayList<Variant>(),new ArrayList<Variant>(),
                new ArrayList<Variant>(),new ArrayList<Variant>());
        var seen = new HashSet<String>();
        var terms = new HashMap<String,String>();
        int below = 0;
        try (var table = open(input.path(),"id","maf",supplied ? "ld_bin" : "ld_score")) {
            for (var row : table) {
                String id = field(row,"id");
                if (!seen.add(id)) throw new IOException("Duplicate variant id " + id);
                double maf = number(field(row,"maf"),"maf");
                if (maf<0 || maf>0.5) throw new IOException("Supply MAF as a fraction between 0 and 0.5");
                if (maf<0.0001 || (strict && maf==0.0001)) {
                    below++;
                    continue;
                }
                boolean target;
                if (regions != null) target = inside(regions,field(row,"chr"),positive(field(row,"position"),"position"));
                else target = switch (field(row,"in_wes")) {
                    case "1" -> true;
                    case "0" -> false;
                    default -> throw new IOException("Use in_wes 0 or 1");
                };
                String ld = supplied ? field(row,"ld_bin") : "";
                if (supplied && !Set.of("Low","High").contains(ld)) throw new IOException("Use ld_bin Low or High");
                double score = supplied ? 0 : number(field(row,"ld_score"),"ld_score");
                if (target) terms.put(id,json==null ? field(row,"consequence") : null);
                int bin = maf<0.001 ? 0 : maf<0.01 ? 1 : maf<0.1 ? 2 : 3;
                strata.get(bin).add(new Variant(id,maf,score,ld,target));
            }
        }
        if (seen.size()==below) throw new VariantScoreAnalysis.Unavailable("Supply eligible variants above the MAF floor");
        if (below>0) warnings.add("Excluded " + below + " variants at or below the configured MAF floor. Check --minimum.");
        if (json != null) {
            join(json.path(),terms);
            json.check();
            manifest.put("nirvana_sha256",json.sha256());
        }
        int[] conflicts = {0};
        var counts = new HashMap<Bin,Integer>();
        try (var assignments = VariantScoreAnalysis.output(dir,"assignments.tsv","id","maf","maf_bin","ld_bin",
                    "group","component","consequence");
             var summary = VariantScoreAnalysis.output(dir,"counts.tsv","component","maf_bin","ld_bin","group","n");
             var ldSummary = VariantScoreAnalysis.output(dir,"ld.tsv","maf_bin","n","median","low","high")) {
            for (int i=0;i<4;i++) {
                var rows = strata.get(i);
                int n = rows.size(), half = n/2 + n%2, low = 0;
                Object median = "NA";
                if (!supplied && n>0) {
                    rows.sort(Comparator.comparingDouble(Variant::score).thenComparing(Variant::id));
                    double a = rows.get(half-1).score, b = rows.get(n/2).score;
                    median = a/2 + b/2;
                    if (half<n && rows.get(half).score==a)
                        warnings.add("LD ties cross the median in M" + (i+1) + ". Lexicographic variant ID breaks ties.");
                }
                for (int j=0;j<n;j++) {
                    var v = rows.get(j);
                    String ld = supplied ? v.ld : j<half ? "Low" : "High";
                    if (ld.equals("Low")) low++;
                    String labels = terms.get(v.id);
                    if (v.target && labels==null) throw new VariantScoreAnalysis.Unavailable(
                            "Supply the inside-target Nirvana vid " + v.id + " or check exact ID matching");
                    String g = v.target ? group(labels,mixed,conflicts) : "Outside";
                    Bin bin = new Bin(i+1,ld,g);
                    counts.merge(bin,1,Integer::sum);
                    assignments.printRecord(v.id,v.maf,i+1,ld,g,bin.id(),v.target ? labels : "NA");
                }
                ldSummary.printRecord(i+1,n,median,low,n-low);
            }
            for (var bin : BINS) summary.printRecord(bin.id(),bin.maf,bin.ld,bin.group,counts.getOrDefault(bin,0));
        }
        if (conflicts[0]>0) warnings.add("Assigned " + conflicts[0] + " mixed consequence sets using --mixed " + mixed + ".");
        if (counts.size()<24) warnings.add((24-counts.size()) + " empty strata. Use the complete cohort before fitting a 24-component model.");
        if (bed!=null) {
            bed.check();
            manifest.put("targets_sha256",bed.sha256());
        }
        input.check();
        manifest.put("input_sha256",input.sha256());
        manifest.put("eligible",seen.size()-below);
        manifest.put("excluded",below);
        manifest.put("mixed_count",conflicts[0]);
    }

    private record Scope(String name, String group, long count, long total) {
        double scale() { return (double)total/count; }
    }

    private static Map<String,Scope> scopes(Path counts, boolean model) throws IOException {
        Map<String,Long> size = new HashMap<>();
        try (var table = open(counts,"component","n")) {
            for (var row : table) {
                long n = Long.parseLong(field(row,"n"));
                if (model && n==0) throw new IOException("Empty fitted stratum. Check your joint model and counts");
                if (n<0 || size.put(field(row,"component"),n)!=null)
                    throw new IOException("Use nonnegative counts and unique components");
            }
        }
        if (size.size()!=24 || !size.keySet().containsAll(BINS.stream().map(Bin::id).toList()))
            throw new IOException("Provide exactly the 24 components produced by classify");
        Map<String,Scope> scopes = new LinkedHashMap<>();
        for (String scope : SCOPES) for (String group : GROUPS) {
            long n = 0, total = 0;
            for (Bin bin : BINS) if (bin.in(scope)) {
                total = Math.addExact(total,size.get(bin.id()));
                if (bin.group.equals(group)) n = Math.addExact(n,size.get(bin.id()));
            }
            scopes.put(scope+"/"+group,new Scope(scope,group,n,total));
        }
        return scopes;
    }

    private static double[][] covariance(Path file) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i=0;i<BINS.size();i++) index.put(BINS.get(i).id(),i);
        double[][] cov = new double[24][24];
        boolean[][] seen = new boolean[24][24];
        try (var rows = open(file,"component_1","component_2","covariance")) {
            for (var row : rows) {
                String x = field(row,"component_1"), y = field(row,"component_2");
                if (x.equals("err") || y.equals("err")) continue;
                if (!index.containsKey(x) || !index.containsKey(y)) throw new IOException("Unknown covariance component");
                int i=index.get(x), j=index.get(y);
                if (seen[i][j]) throw new IOException("Remove duplicate covariance entries");
                seen[i][j] = true;
                cov[i][j] = number(field(row,"covariance"),"covariance");
            }
        }
        for (int i=0;i<24;i++) for (int j=0;j<=i;j++) {
            if (!seen[i][j] || !seen[j][i] || Math.abs(cov[i][j]-cov[j][i])>1e-12)
                throw new IOException("Provide a complete symmetric 24 by 24 covariance matrix");
            cov[i][j] = cov[j][i] = (cov[i][j]+cov[j][i])/2;
        }
        for (double eigen : new EigenDecomposition(MatrixUtils.createRealMatrix(cov)).getRealEigenvalues())
            if (eigen < -1e-12) throw new IOException("Check the non-positive-semidefinite covariance matrix");
        return cov;
    }

    private static void emit(VariantScoreAnalysis.TableWriter out, String trait, Scope s, double share,
                             Double se, int[] notes) throws IOException {
        if (s.count<=0) throw new IOException("No variants for " + s.name + " " + s.group);
        if (share<0 || share>1) notes[0]++;
        double enrichment = share*s.scale();
        if (!Double.isFinite(enrichment) || (se!=null && (se<0 || !Double.isFinite(se*s.scale()))))
            throw new IOException("Check component sums and standard errors for " + trait);
        Object p = "NA";
        if (se==null || se==0) notes[1]++;
        else {
            double prob = Erf.erfc(Math.abs(enrichment-1)/(se*s.scale()*Math.sqrt(2)));
            if (prob==0) notes[2]++;
            p = prob;
        }
        out.printRecord(trait,s.name,s.group,s.count,s.total,share,se==null ? "NA" : se,
                enrichment,se==null ? "NA" : se*s.scale(),p);
    }

    private static void components(Path input, double[][] cov, Map<String,Scope> scopes,
                                   VariantScoreAnalysis.TableWriter out, int[] notes) throws IOException {
        Map<String,Double> estimates = new HashMap<>();
        try (var table = open(input,"component","variance")) {
            for (var row : table) {
                String name = field(row,"component");
                if (name.equals("err") || name.equals("total_genetic")) continue;
                if (estimates.put(name,number(field(row,"variance"),"variance"))!=null)
                    throw new IOException("Duplicate variance component " + name);
            }
        }
        if (estimates.size()!=24 || !estimates.keySet().containsAll(BINS.stream().map(Bin::id).toList()))
            throw new IOException("Supply each of the 24 jointly fitted variance components exactly once");
        for (Scope s : scopes.values()) {
            double numerator = 0, total = 0;
            for (Bin b : BINS) if (b.in(s.name)) {
                total += estimates.get(b.id());
                if (b.group.equals(s.group)) numerator += estimates.get(b.id());
            }
            if (!(total>0) || !Double.isFinite(total))
                throw new IOException("Require a finite positive total genetic variance for " + s.name);
            double share = numerator/total;
            Double se = null;
            if (cov != null) {
                double[] g = new double[24];
                for (int i=0;i<24;i++) {
                    Bin b = BINS.get(i);
                    if (b.in(s.name)) g[i] = ((b.group.equals(s.group) ? 1 : 0) - share)/total;
                }
                double var = 0;
                for (int i=0;i<24;i++) for (int j=0;j<24;j++) var += g[i]*g[j]*cov[i][j];
                if (var < -1e-12) throw new IOException("Negative delta variance. Check the fitted covariance matrix");
                se = Math.sqrt(Math.max(0,var));
            }
            emit(out,"joint",s,share,se,notes);
        }
    }

    private static void enrich(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Pin estimates = input(o,"input"), size = input(o,"counts");
        String mode = option(o,"mode","components","shares","reported");
        Map<String,Scope> groups = scopes(size.path(),mode.equals("components"));
        int[] notes = new int[3];
        try (var out = VariantScoreAnalysis.output(dir,"enrichment.tsv","trait","scope","group","n","total",
                "share","se_share","enrichment","se_enrichment","p_vs_one")) {
            if (mode.equals("components")) {
                var pin = o.containsKey("covariance") ? input(o,"covariance") : null;
                components(estimates.path(),pin==null ? null : covariance(pin.path()),groups,out,notes);
                if (pin!=null) {
                    pin.check();
                    manifest.put("covariance_sha256",pin.sha256());
                }
            } else {
                if (o.containsKey("covariance")) throw new IOException("Use --covariance only with --mode components");
                boolean reported = mode.equals("reported");
                String value = reported ? "enrichment" : "share", error = "se_" + value;
                var seen = new HashSet<List<String>>();
                try (var table = open(estimates.path(),"trait","scope","group",value)) {
                    for (var row : table) {
                        String trait = field(row,"trait");
                        String name = field(row,"scope") + "/" + field(row,"group");
                        Scope s = groups.get(name);
                        if (s==null || !seen.add(List.of(trait,name)))
                            throw new IOException("Use unique trait/scope/group rows and valid scope and group names");
                        double divisor = reported ? s.scale() : 1;
                        String text = row.isMapped(error) ? field(row,error) : "NA";
                        emit(out,trait,s,number(field(row,value),value)/divisor,
                                text.equals("NA") ? null : number(text,error)/divisor,notes);
                    }
                }
                if (seen.isEmpty()) throw new IOException("Supply at least one estimate");
            }
        }
        if (notes[0]>0) warnings.add(notes[0] + " fitted shares outside [0,1] were retained. Check unconstrained estimates.");
        if (notes[1]>0) warnings.add(notes[1] + " rows lack positive standard errors. Supply covariance or summary SEs for Wald tests.");
        if (notes[2]>0) warnings.add(notes[2] + " normal tails underflowed to zero. Treat these values as below floating-point precision.");
        estimates.check();
        size.check();
        manifest.put("input_sha256",estimates.sha256());
        manifest.put("counts_sha256",size.sha256());
        manifest.put("estimate_mode",mode);
    }
}
