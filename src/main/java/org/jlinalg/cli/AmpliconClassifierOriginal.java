/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Local execution of the tagged human tumour AmpliconClassifier release. */
final class AmpliconClassifierOriginal {
    static final Set<String> OPTIONS = Set.of("out", "input", "ref", "script", "data-repo", "python",
            "timeout", "expected-version", "min-cn", "min-de", "no-lc-filter", "add-chr-tag", "subset-bed");
    static final Set<String> CLASSIFY_OPTIONS = Set.of("out", "input", "ref", "script", "data-repo", "python",
            "timeout", "expected-version", "min-flow", "min-size", "decomposition-strictness", "force",
            "report-complexity", "verbose-classification", "exclude-bed", "no-lc-filter", "add-chr-tag");
    private static final String COMMON = "--input FILE --ref hg19|GRCh37|GRCh38 --script FILE --data-repo DIR --out NEW "
            + "[--python PATH --expected-version 0.4.11 --no-lc-filter true|false --add-chr-tag true|false --timeout SECONDS]";
    static final String HELP = "ampliconclassifier similarity-original " + COMMON
            + " [--min-cn 4.5 --min-de 1 --subset-bed FILE]\n";
    static final String CLASSIFY_HELP = "ampliconclassifier classify-original " + COMMON
            + " [--report-complexity true|false --verbose-classification true|false --min-flow 1 --min-size 5000 "
            + "--decomposition-strictness 0.1 --force true|false --exclude-bed FILE]\n";
    private static final String SIM = "amplicon_similarity.py";
    private static final String CLASS = "amplicon_classifier.py";
    private static final String SCORES_HEADER = "Amp1\tAmp2\tSimilarityScore\tSimScorePercentile\tSimScorePvalue"
            + "\tAsymmetricScore1\tAsymmetricScore2\tGenomicSegmentScore1\tGenomicSegmentScore2\tBreakpointScore1"
            + "\tBreakpointScore2\tJaccardGenomicSegment\tJaccardBreakpoint\tNumSharedBPs\tAmp1NumBPs\tAmp2NumBPs"
            + "\tAmpOverlapLen\tAmp1AmpLen\tAmp2AmpLen";
    private static final Map<String,String> SOURCE = Map.of(
            SIM, "6d774ad94fa23962423aac689456f58634602a7910e0d2c9e660f9e980704cc4",
            CLASS, "22d536be87f72cca3d09e7d9b4985505696bd39a19a927a228bbd9d559d48e3f",
            "ac_util.py", "8b401787950837cff0905c42e5af7d2f72738112e6515283256925e6fede3614",
            "ac_io.py", "69f1338f63f457c1f7976047c397f309372f33c4aff3e37e1da06952f8645bac",
            "ac_annotation.py", "3317d93c4279c60e882745e7f54607ffc9f606cbfae58d838d95ff030b644a3a",
            "radar_plotting.py", "7f97878a0c45498f641f7bbe68377db85f171cc73ce16233d422853b0ec834e1",
            "resources/combined_oncogene_list.txt", "86ba9162c5604dbc601807f9ddf00e012bd79284b63135b94df250be371093eb",
            "resources/patch_regions.tsv", "18fa3dfab7495dc0d87400fbb7cafa0fe3375e7dcb3a2e96148ee7622c031da2",
            "resources/sorted_background_scores.txt", "c72be685b7d62d5c18d223c34eb3e96c4620ca1258604c8bf3b8cd2f7fcd93b6");
    private static final Pattern AMP = Pattern.compile("([A-Za-z0-9][A-Za-z0-9._+-]*)_(amplicon[0-9]+)_cycles\\.txt");
    private static final Pattern SAMPLE = Pattern.compile("[A-Za-z0-9][A-Za-z0-9._+-]*");
    private static final String LAUNCH = """
            import os,runpy,sys
            root,script=sys.argv[1:3]
            os.environ['AA_DATA_REPO']=root
            os.environ['MPLCONFIGDIR']=os.path.abspath('mpl')
            os.environ['MPLBACKEND']='Agg'
            sys.path.insert(0,os.path.dirname(script))
            sys.argv=[script]+sys.argv[3:]
            try:
                runpy.run_path(script,run_name='__main__')
            except ModuleNotFoundError as e:
                print('Install missing original Python dependency: '+str(e),file=sys.stderr)
                sys.exit(3)
            """;
    private AmpliconClassifierOriginal() {}
    record Input(String sample, String number, String similarityId, Path cycles, Path graph) {
        String classSample() {
            int cut = sample.lastIndexOf("_amplicon");
            return cut < 0 ? sample : sample.substring(0, cut);
        }
        String prefix() { return classSample() + "_" + number; }
    }

    static List<Input> inputs(Path manifest, boolean classify) throws IOException {
        Path root = manifest.toAbsolutePath().getParent();
        var seen = new HashSet<String>();
        var result = new ArrayList<Input>();
        try (var lines = Files.newBufferedReader(manifest)) {
            if (!"sample\tcycles\tgraph".equals(lines.readLine()))
                throw new IOException("Use the TSV header sample, cycles, graph (tab-separated)");
            String line;
            while ((line = lines.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 3 || !SAMPLE.matcher(f[0]).matches() || f[1].isBlank() || f[2].isBlank())
                    throw new IOException("Invalid sample or empty input path at manifest line " + (result.size()+2));
                Path cycle = root.resolve(f[1]).normalize(), graph = root.resolve(f[2]).normalize();
                var suffix = AMP.matcher(cycle.getFileName().toString());
                if (!suffix.matches()) throw new IOException("Expected original <sample>_ampliconN_cycles.txt filename: " + cycle);
                String stem = suffix.group(1) + "_" + suffix.group(2);
                if (!graph.getFileName().toString().equals(stem + "_graph.txt"))
                    throw new IOException("Supply corresponding original cycle and graph files for " + stem);
                var row = new Input(f[0], suffix.group(2), stem.startsWith("AA") ? f[0] : stem, cycle, graph);
                String id = classify ? row.prefix() : row.similarityId();
                if (row.classSample().isEmpty() || !seen.add(id))
                    throw new IOException("Duplicate/ambiguous original amplicon key " + id + ". Use distinct sample and amplicon names");
                result.add(row);
            }
        }
        if (result.isEmpty()) throw new IOException("The manifest contains no amplicons");
        return result;
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        execute(opts, out, manifest, warnings, false);
    }
    static void classify(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        execute(opts, out, manifest, warnings, true);
    }
    private static void execute(Map<String,String> opts, Path out, Map<String,Object> manifest,
                                List<String> warnings, boolean classify) throws Exception {
        String ref = FollowupSupport.required(opts,"ref");
        if (!Set.of("hg19","GRCh37","GRCh38").contains(ref)) throw new IOException("Choose hg19, GRCh37 or GRCh38");
        if (!"0.4.11".equals(opts.getOrDefault("expected-version","0.4.11")))
            throw new IOException("This adapter supports exact upstream 0.4.11");
        String entry = classify ? CLASS : SIM;
        Path script = configured(opts, "script", "the tagged 0.4.11 " + entry);
        Path repo = configured(opts, "data-repo", "the build-matched AmpliconArchitect data repository");
        if (!entry.equals(script.getFileName().toString())) throw new IOException("Set --script to the tagged " + entry);
        var pins = new LinkedHashMap<String,Impute5Original.Pin>();
        var sources = classify ? List.of(CLASS,"ac_util.py","ac_io.py","ac_annotation.py","radar_plotting.py",
                "resources/combined_oncogene_list.txt","resources/patch_regions.tsv")
                : List.of(SIM,"resources/sorted_background_scores.txt");
        for (String s : sources) {
            var pin = pin(pins, "source/"+s, script.getParent().resolve(s));
            if (!SOURCE.get(s).equals(pin.sha256()))
                throw new VariantScoreAnalysis.Unavailable("Restore the complete tagged AmpliconClassifier 0.4.11 source. Mismatched " + s);
        }
        boolean filter = !FollowupSupport.bool(opts,"no-lc-filter",false);
        Path build = repo.resolve(ref);
        Path list = build.resolve("file_list.txt");
        pin(pins,"annotation/file_list.txt",list);
        var dict = new LinkedHashMap<String,String>();
        for (String line : Files.readAllLines(list)) {
            String[] kv = line.strip().split("\\s+");
            if (kv.length == 2) dict.put(kv[0],kv[1]);
        }
        if (filter || classify) for (String k : List.of("mapability_exclude_filename","conserved_regions_filename"))
            reference(pins,dict,build,k);
        if (classify) reference(pins,dict,build,"gene_filename");
        Path table = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath();
        pin(pins,"manifest",table);
        List<Input> rows = inputs(table,classify);
        List<String> args = new ArrayList<>();
        String python = FollowupSupport.executable(opts.getOrDefault("python", "python3"));
        args.addAll(List.of(python,"-B","-c",LAUNCH,repo.toString(),script.toString(),
                "-i","inputs.tsv","--ref",ref,"-o",out.resolve("stock/AC").toAbsolutePath().toString()));
        addFlag(opts,args,"add-chr-tag","--add_chr_tag",false);
        addFlag(opts,args,"no-lc-filter","--no_LC_filter",false);
        if (classify) {
            addFlag(opts,args,"report-complexity","--report_complexity",true);
            addFlag(opts,args,"verbose-classification","--verbose_classification",true);
            addFlag(opts,args,"force","--force",false);
            number(opts,args,"min-flow","--min_flow",1,Double.MAX_VALUE);
            number(opts,args,"min-size","--min_size",5000,Double.MAX_VALUE);
            number(opts,args,"decomposition-strictness","--decomposition_strictness",0.1,1);
        } else {
            number(opts,args,"min-cn","--min_cn",4.5,Double.MAX_VALUE);
            int minimum = FollowupSupport.integer(opts,"min-de",1,0,Integer.MAX_VALUE);
            args.addAll(List.of("--min_de",Integer.toString(minimum)));
            if (minimum > 1) warnings.add("The released 0.4.11 code uses --min_de as a zero-versus-positive switch. Values above one still admit a single breakpoint.");
        }
        String bedKey = classify ? "exclude-bed" : "subset-bed";
        if (opts.containsKey(bedKey)) {
            Path bed = Path.of(opts.get(bedKey)).toAbsolutePath();
            pin(pins,bedKey,bed);
            args.addAll(List.of("--"+bedKey.replace('-','_'),bed.toString()));
        }
        int timeout = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path stock = Files.createDirectory(out.resolve("stock")), temp = Files.createDirectory(out.resolve("original-inputs"));
        try {
            try (var w = Files.newBufferedWriter(temp.resolve("inputs.tsv"))) {
                int i = 0;
                for (Input row : rows) {
                    String prefix = "item"+(++i)+"/";
                    Path item = Files.createDirectory(temp.resolve(prefix));
                    for (Path src : List.of(row.cycles(),row.graph())) {
                        pin(pins,prefix+src.getFileName(),src);
                        Files.copy(src,item.resolve(src.getFileName()));
                    }
                    w.write(row.sample()+"\t"+prefix+row.cycles().getFileName()+"\t"+prefix+row.graph().getFileName()+"\n");
                }
            }
            Path log = out.resolve("original.log");
            int status = Impute5Original.process(args, log, temp, timeout);
            if (status == 3) throw new VariantScoreAnalysis.Unavailable("Install the original Python dependencies and retry. "+Impute5Original.diagnostic(log));
            if (status != 0) throw new IOException(entry+" exited "+status+". Verify the assembly, cycle/graph pair and original dependencies. "+Impute5Original.diagnostic(log));
            if (classify) inspectClasses(opts,stock,out,rows,manifest,warnings);
            else inspectScores(stock,rows,manifest,warnings);
            try (var lines=Files.lines(log)) {
                lines.filter(s->s.toLowerCase(java.util.Locale.ROOT).contains("warning")).distinct().limit(8).forEach(warnings::add);
            }
            var hashes = new LinkedHashMap<String,String>();
            for (var e:pins.entrySet()) { e.getValue().check(); hashes.put(e.getKey(),e.getValue().sha256()); }
            manifest.put("source_sha256",hashes);
            manifest.put("ampliconclassifier_version","0.4.11");
            manifest.put("reference_build",ref);
            manifest.put("amplicons",rows.size());
        } finally { FollowupSupport.removeTree(temp); }
    }
    private static Impute5Original.Pin pin(Map<String,Impute5Original.Pin> pins,String key,Path path) throws IOException {
        var value = Impute5Original.Pin.read(path);
        pins.put(key,value);
        return value;
    }
    private static void reference(Map<String,Impute5Original.Pin> pins,Map<String,String> dict,Path build,String key) throws IOException {
        if (!dict.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Restore an original "+build.getFileName()+" file_list.txt with "+key);
        Path target = build.resolve(dict.get(key)).normalize();
        if (!target.startsWith(build)) throw new IOException("Invalid reference path for "+key);
        pin(pins,"annotation/"+key,target);
    }
    private static Path configured(Map<String,String> opts,String key,String action) throws IOException {
        String val=opts.get(key);
        if (val == null || val.isBlank()) throw new VariantScoreAnalysis.Unavailable("Provide --"+key+" pointing to "+action);
        return Path.of(val).toAbsolutePath().normalize();
    }
    private static void addFlag(Map<String,String> opts,List<String> args,String key,String flag,boolean def) {
        if (FollowupSupport.bool(opts,key,def)) args.add(flag);
    }
    private static void number(Map<String,String> opts,List<String> args,String key,String flag,double def,double max) throws IOException {
        double v=FollowupSupport.number(opts,key,def);
        if (!Double.isFinite(v) || v < 0 || v > max) throw new IOException("Invalid --"+key+" value");
        args.addAll(List.of(flag,Double.toString(v)));
    }
    private static void inspectScores(Path stock,List<Input> inputs,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Set<String> ids = new HashSet<>(), pairs = new HashSet<>();
        inputs.forEach(row->ids.add(row.similarityId()));
        try (var reader = Files.newBufferedReader(stock.resolve("AC_amplicon_similarity_scores.tsv"))) {
            if (!SCORES_HEADER.equals(reader.readLine())) throw new IOException("Unexpected original similarity table header");
            for (String line; (line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=19 || !ids.contains(f[0]) || !ids.contains(f[1]) || f[0].equals(f[1]))
                    throw new IOException("Unknown or malformed original similarity pair");
                String key=f[0].compareTo(f[1])<0 ? f[0]+"\t"+f[1] : f[1]+"\t"+f[0];
                if (!pairs.add(key)) throw new IOException("Duplicate original pair "+key);
                for (int j=2;j<f.length;j++) if (!Double.isFinite(Double.parseDouble(f[j])))
                    throw new IOException("Nonfinite original similarity field "+j);
            }
        }
        manifest.put("eligible_pairs",pairs.size());
        if (pairs.isEmpty()) warnings.add("No eligible pair was returned. Supply at least two distinct amplicons and check their amplified overlap, CN, discordant-edge and regional filters.");
    }
    private static void inspectClasses(Map<String,String> opts,Path stock,Path out,List<Input> rows,
                                       Map<String,Object> manifest,List<String> warnings) throws IOException {
        var byPrefix = new LinkedHashMap<String,Input>();
        var missing = new HashSet<String>();
        var numbers = new HashSet<String>();
        boolean sharedNumber=false;
        for (var r:rows) {
            byPrefix.put(r.prefix(),r); missing.add(r.prefix());
            if (!numbers.add(r.number())) sharedNumber=true;
        }
        try (var reader = Files.newBufferedReader(stock.resolve("AC_amplicon_classification_profiles.tsv"))) {
            String h=reader.readLine();
            if (h==null || !h.startsWith("sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\tecDNA_amplicons"))
                throw new IOException("Unexpected classification profile header");
            for (String line; (line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length<6 || f[2].isBlank() || !missing.remove(f[0]+"_"+f[1])) throw new IOException("Unknown or duplicate classification profile");
            }
        }
        if (!missing.isEmpty()) throw new IOException("Original profiles omitted "+missing.size()+" submitted amplicons");
        if (!Files.isDirectory(stock.resolve("AC_annotated_cycles_files"))) throw new IOException("Missing original corrected-cycle directory");
        if (FollowupSupport.bool(opts,"report-complexity",true)) {
            try (var r=Files.newBufferedReader(stock.resolve("AC_feature_entropy.tsv"))) {
                if (!"sample\tamplicon\tfeature\ttotal_feature_entropy\tdecomp_entropy\tAmp_nseg_entropy".equals(r.readLine()))
                    throw new IOException("Unexpected original feature-entropy schema");
                int count=0;
                for (String line; (line=r.readLine())!=null;) {
                    String[] f=line.split("\t",-1);
                    if (f.length!=6 || !byPrefix.containsKey(f[0]+"_"+f[1])) throw new IOException("Malformed feature-entropy row");
                    for(int i=3;i<6;i++) if (!Double.isFinite(Double.parseDouble(f[i]))) throw new IOException("Nonfinite original feature entropy");
                    count++;
                }
                manifest.put("entropy_feature_rows",count);
            }
        }
        try (var r=Files.newBufferedReader(stock.resolve("AC_features_to_graph.txt"));
             var w=VariantScoreAnalysis.output(out,"feature-graphs.tsv","feature","sample","amplicon","intervals","graph")) {
            for (String line; (line=r.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if (fields.length!=2) throw new IOException("Malformed original feature mapping");
                Path interval=Path.of(fields[0]).toAbsolutePath().normalize();
                if (!interval.getParent().equals(stock.resolve("AC_classification_bed_files").toAbsolutePath())
                        || !Files.isRegularFile(interval)) throw new IOException("Unresolved original feature interval: "+interval);
                String name=interval.getFileName().toString();
                var m=Pattern.compile("^(.+_amplicon[0-9]+)_(.+)_intervals\\.bed$").matcher(name);
                if (!m.matches() || !byPrefix.containsKey(m.group(1))) throw new IOException("Unresolved original feature name: "+name);
                var row=byPrefix.get(m.group(1));
                w.printRecord(m.group(2),row.classSample(),row.number(),out.toAbsolutePath().relativize(interval).toString(),row.graph().toString());
            }
        }
        if (sharedNumber) warnings.add("0.4.11 keys the stock feature-to-graph links by amplicon number across samples. Use feature-graphs.tsv for the verified sample-specific original graph paths.");
        manifest.put("classified_amplicons",rows.size());
    }
}
