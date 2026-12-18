/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;

/** Native pairwise DNA dot plots and common-substring statistics for R029. */
public final class FlexiDotCli {
    private FlexiDotCli() {}
    private static final String HELP = """
            flexidot pair --reference LOCUS.fa --reads SELECTED.fa --out NEW
            flexidot pair --fasta MULTI.fa --out NEW [--first-only true|false]
              [--word-size 50] [--style study|classic] [--no-config]
              Pairwise DNA mode 1 with literal IUPAC matches, both strands and at most 49% N.
              Reference mode compares each selected read (Y) to one locus (X). Study style
              shows Y increasing up. FASTA mode compares each earlier record (Y) to later
              records (X) in input order. Classic style shows Y increasing down.
              Default word size 50 follows R029. Plain or .gz FASTA, unique first-token IDs.
              See pairs.tsv, segments.tsv and the per-pair SVGs. SKIP3 restore missing files.
              FAIL2 fix invalid input or options. NO_RESULT means no shared eligible words.
              Inspect WARNINGS.md and analysis-status.json. See docs/literature/flexidot.md.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!args[0].equals("pair")) throw new IllegalArgumentException("Choose flexidot pair");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("fasta","reference","reads","first-only","style","word-size","out"));
            FollowupSupport.transaction(options,"flexidot pair",(root,manifest) -> {
                String status;
                Path dir = Files.createDirectory(root.resolve("run"));
                try {
                    long matched = analyze(options,dir,manifest,warnings);
                    status = matched == 0 ? "NO_RESULT" : "completed";
                    if (matched == 0)
                        warnings.add(0,"NO_RESULT. No eligible shared words. Check input sequences, lengths and N content.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean missing = ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof AccessDeniedException;
                    status = missing ? "skipped" : "failed";
                    code[0] = missing ? 3 : 2;
                    warnings.add(0,(missing ? "SKIP3. Restore the missing FASTA or check read access. " :
                            "FAIL2. Check FASTA records, word size, options and write permissions. ") +
                            message(ex) + ". See flexidot --help and retry in a new output directory.");
                }
                if (code[0] == 0) {
                    for (String name : List.of("pairs.tsv","segments.tsv","plots"))
                        Files.move(dir.resolve(name),root.resolve(name));
                }
                FollowupSupport.removeTree(dir);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),
                        "# flexidot pair — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+message(e)+". Check flexidot --help and use a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }

    private record Sequence(String id, String bases) {
        int length() { return bases.length(); }
    }

    private static List<Sequence> read(Path file, Set<String> ids, List<String> warnings) throws IOException {
        List<Sequence> seqs = new ArrayList<>();
        String id = null;
        StringBuilder dna = new StringBuilder();
        long gaps = 0;
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            String line;
            int number = 0;
            while ((line = reader.readLine()) != null) {
                number++;
                if (line.isBlank()) continue;
                if (line.startsWith(">")) {
                    if (id != null) add(seqs,id,dna);
                    dna.setLength(0);
                    id = line.substring(1).strip().split("\\s+",2)[0];
                    if (id.isBlank() || id.codePoints().anyMatch(Character::isISOControl))
                        throw new IOException("Invalid FASTA ID on line "+number);
                    if (!ids.add(id)) throw new IOException("Duplicate first-token FASTA ID on line "+number);
                } else {
                    if (id == null) throw new IOException("Expected a FASTA header before sequence on line "+number);
                    for (int i = 0; i < line.length(); ++i) {
                        char c = line.charAt(i);
                        if (c == ' ' || c == '\t') continue;
                        if (c == '-') { gaps++; continue; }
                        if (c >= 'a' && c <= 'z') c -= 'a'-'A';
                        if ("ACGTRYSWKMBDHVN".indexOf(c) < 0)
                            throw new IOException("Use IUPAC DNA, not protein or RNA, on line "+number);
                        dna.append(c);
                    }
                }
            }
            if (id == null) throw new IOException("No FASTA records");
            add(seqs,id,dna);
        }
        if (gaps > 0) warnings.add("WARNING. Removed "+gaps+" gap characters. Coordinates refer to ungapped sequences.");
        return seqs;
    }
    private static void add(List<Sequence> seqs,String id,StringBuilder dna) throws IOException {
        if (dna.isEmpty()) throw new IOException("Empty or all-gap FASTA record "+(seqs.size()+1));
        seqs.add(new Sequence(id,dna.toString()));
    }

    private static long analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean ref = !opts.containsKey("fasta");
        if (ref && opts.containsKey("first-only") ||
                !ref && (opts.containsKey("reads") || opts.containsKey("reference")))
            throw new IOException("Choose --reference and --reads, or --fasta with optional --first-only");
        boolean firstOnly = FollowupSupport.bool(opts,"first-only",false);
        String style = opts.getOrDefault("style",ref ? "study" : "classic");
        if (!Set.of("study","classic").contains(style)) throw new IOException("Use --style study or classic");
        int word = FollowupSupport.integer(opts,"word-size",50,1,Integer.MAX_VALUE);
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : ref ? List.of("reference","reads") : List.of("fasta")) {
            var pin = AnalysisFileSupport.input(opts,key);
            pins.put(key,pin);
            hashes.put(key,pin.sha256());
        }
        manifest.put("input_sha256",hashes);
        manifest.put("plotting_mode",1);
        manifest.put("word_size",word);
        manifest.put("style",style);
        manifest.put("pair_selection",ref ? "each_read_vs_reference" : firstOnly ? "first_only" : "all");
        manifest.put("comparison_baseline","FlexiDot v1.06");
        manifest.put("coordinates","ungapped_1_based_inclusive");
        manifest.put("external_execution",false);
        warnings.add("R029 reported word size 50 and plotting mode 1 without a version. " +
                "The comparison baseline is FlexiDot v1.06. Check the assembly, interval and strand. " +
                "Axes are local to each ungapped sequence. A matching line is not a variant call.");
        if (word != 50) warnings.add("WARNING. Word size differs from the 50 bases used in R029.");
        var ids = new HashSet<String>();
        List<Sequence> x, y;
        if (ref) {
            x = read(pins.get("reference").path(),ids,warnings);
            if (x.size() != 1) throw new IOException("Supply exactly one extracted reference locus");
            y = read(pins.get("reads").path(),ids,warnings);
        } else {
            x = y = read(pins.get("fasta").path(),ids,warnings);
            if (x.size() < 2) throw new IOException("Supply two or more FASTA records");
        }
        Path plots = Files.createDirectory(dir.resolve("plots"));
        long count = 0, empty = 0, shortPairs = 0;
        try (var pairs = Files.newBufferedWriter(dir.resolve("pairs.tsv"));
             var segments = Files.newBufferedWriter(dir.resolve("segments.tsv"))) {
            pairs.write("pair\tx_id\ty_id\tx_length\ty_length\tforward_lcs\tforward_pct_min\treverse_lcs\treverse_pct_min\tsegments\tstatus\tplot\n");
            segments.write("pair\tstrand\tx1\ty1\tx2\ty2\tlength\n");
            int rows = ref ? y.size() : firstOnly ? 1 : y.size() - 1;
            for (int i = 0; i < rows; i++) {
                for (int j = ref ? 0 : i + 1; j < x.size(); j++) {
                    Sequence a = x.get(j), b = y.get(i);
                    int min = Math.min(a.length(),b.length());
                    if (word > min) shortPairs++;
                    var result = FlexiDotMatch.compare(a.bases(),b.bases(),word);
                    boolean blank = result.segments().isEmpty();
                    if (blank) empty++;
                    String label = String.format(Locale.ROOT,"pair-%06d",++count);
                    String file = label+".svg";
                    FlexiDotPlot.write(plots.resolve(file),a.id(),a.length(),b.id(),b.length(),
                            word,result.segments(),style.equals("study"));
                    pairs.write(label+"\t"+a.id()+"\t"+b.id()+"\t"+a.length()+"\t"+b.length()+
                            "\t"+result.forward()+"\t"+percent(result.forward(),min)+
                            "\t"+result.reverse()+"\t"+percent(result.reverse(),min)+
                            "\t"+result.segments().size()+"\t"+(blank ? "NO_RESULT" : "completed")+"\tplots/"+file+"\n");
                    for (var line : result.segments()) {
                        segments.write(label+"\t"+(line.reverse() ? "-" : "+")+"\t"+line.x1()+"\t"+line.y1()+
                                "\t"+line.x2()+"\t"+line.y2()+"\t"+line.length()+"\n");
                    }
                }
            }
        }
        for (var p : pins.values()) {
            p.check();
            if (!FollowupSupport.hash(p.path()).equals(p.sha256())) throw new IOException("Input FASTA changed");
        }
        manifest.put("pairs",count);
        manifest.put("empty_pairs",empty);
        if (shortPairs > 0) warnings.add("WARNING. In "+shortPairs+" pairs a sequence was shorter than the word size.");
        if (empty > 0) warnings.add("NO_RESULT for "+empty+" of "+count+" pairs. Inspect pairs.tsv and the selected inputs.");
        return count - empty;
    }

    // Python 2 round(value, 3) rounds the binary floating-point value, including exact half cases.
    private static String percent(int longest,int shorter) {
        return new BigDecimal(longest * 100.0 / shorter).setScale(3,RoundingMode.HALF_UP).toPlainString();
    }
}
