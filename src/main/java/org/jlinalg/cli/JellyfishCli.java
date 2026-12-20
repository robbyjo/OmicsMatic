/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Native canonical reference counts and Locityper 0.18.0 locus projections. */
public final class JellyfishCli {
    private JellyfishCli() {}

    private static final String HELP = """
            jellyfish count --reference FASTA [--k 25] [--lower-count 1] [--out-counter-len 4]
              [--memory-mib 128] --out NEW
            jellyfish query --database counts.jf --input FASTA --out NEW
            jellyfish locus --database counts.jf --locus reference.fa [--haplotypes alleles.fa]
              [--compare kmers.bin.lz4] --out NEW
            jellyfish verify --database counts.jf --out NEW
            Native Java. Use one assembly and plain or gzip FASTA with unique IDs. Counting
            uses both strands, k=1..31, 1..4 byte counts and 1..1024 MiB of sorting space.
            Allow extra heap and disk for temporary runs. The Locityper guide recommends
            --k 25 --lower-count 2 --out-counter-len 2. Query returns raw stored values.
            Locus needs an odd k and one reference region. Supply haplotypes in panel order.
            Read WARNINGS.md and analysis-status.json. SKIP3 missing inputs, FAIL2 invalid
            data or options, NO_RESULT no retained words or windows.
            """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            Set<String> allowed=switch (op) {
                case "count" -> Set.of("reference","k","lower-count","out-counter-len","memory-mib","out");
                case "query" -> Set.of("database","input","out");
                case "locus" -> Set.of("database","locus","haplotypes","compare","out");
                case "verify" -> Set.of("database","out");
                default -> throw new IllegalArgumentException("Unknown jellyfish operation.");
            };
            var opts=options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] exit={0};
            List<String> alerts=new ArrayList<>();
            externalTransaction(opts,"jellyfish "+op,(dir,meta) -> {
                String status;
                try {
                    Map<String,Path> inputs=new LinkedHashMap<>();
                    Map<String,String> checksums=new LinkedHashMap<>();
                    for (String key : List.of("database","reference","input","locus","haplotypes","compare")) {
                        if (!allowed.contains(key) || !opts.containsKey(key) && (key.equals("haplotypes") || key.equals("compare"))) continue;
                        String value=opts.getOrDefault(key,"");
                        Path p=Path.of(value);
                        if (value.isBlank() || !Files.isRegularFile(p) || !Files.isReadable(p))
                            throw new Missing("Supply a readable --"+key+" file.");
                        inputs.put(key,p.toRealPath());
                        checksums.put(key,hash(p));
                    }
                    meta.put("input_sha256",checksums);
                    long n;
                    if (op.equals("count")) n=count(opts,inputs.get("reference"),dir,meta,alerts);
                    else try (var db=JellyfishDatabase.open(inputs.get("database"))) {
                        db.verify();
                        meta.put("k",db.k());
                        meta.put("counter_bytes",db.counterBytes());
                        meta.put("stored",db.records());
                        n=switch (op) {
                            case "query" -> query(db,inputs.get("input"),dir,meta,alerts);
                            case "locus" -> locus(db,inputs,dir,meta,alerts);
                            default -> {
                                Files.writeString(dir.resolve("stats.tsv"),"k\tcounter_bytes\tstored\n"
                                        +db.k()+"\t"+db.counterBytes()+"\t"+db.records()+"\n");
                                yield db.records();
                            }
                        };
                    }
                    for (var e : inputs.entrySet()) {
                        if (!hash(e.getValue()).equals(checksums.get(e.getKey())))
                            throw new IOException("Input changed during the analysis. Use stable source files.");
                    }
                    status=n==0 ? "no_result" : "completed";
                    if (n==0) alerts.add("NO_RESULT. No qualifying words or windows. Check sequence lengths, ambiguous bases, k and filters.");
                } catch (Missing missing) {
                    status="skipped";
                    exit[0]=3;
                    alerts.add("SKIP3. ANALYSIS SKIPPED. "+missing.getMessage());
                } catch (Exception e) {
                    status="failed";
                    exit[0]=2;
                    alerts.add("FAIL2. ANALYSIS FAILED. "+e.getMessage()+" Check jellyfish --help, the reference, database and available storage.");
                }
                if (exit[0]!=0) {
                    for (String file : List.of("stats.tsv","counts.jf","query.tsv","locus.tsv","kmers.bin.lz4"))
                        Files.deleteIfExists(dir.resolve(file));
                }
                meta.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# Jellyfish "+op+" — "+status+"\n\n"
                        +(alerts.isEmpty() ? "No warnings." : String.join("\n\n",alerts))+"\n");
            });
            alerts.forEach(err::println);
            out.println("Review WARNINGS.md, analysis-status.json and manifest.yaml. Keep sample sequences private.");
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. "+failure.getMessage()+" Use jellyfish --help and choose a new writable directory.");
            return 2;
        }
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    private static void summarize(JellyfishWords.Summary s, Map<String,Object> meta, List<String> alerts) {
        meta.put("sequences",s.sequences());
        meta.put("bases",s.bases());
        meta.put("ambiguous_bases",s.ambiguous());
        meta.put("crlf_sequence_lines",s.crlfLines());
        if (s.crlfLines()>0) alerts.add("CRLF in sequence lines. Like Jellyfish 2.2.10 on Linux, CR breaks windows. Use LF for continuous wrapped sequences.");
        if (s.ambiguous()>0) alerts.add("AMBIGUOUS BASES. Windows spanning "+s.ambiguous()+" ambiguous bases were excluded.");
    }

    private static long count(Map<String,String> opts, Path ref, Path dir, Map<String,Object> meta,
                              List<String> alerts) throws IOException {
        int k=integer(opts,"k",25,1,31), width=integer(opts,"out-counter-len",4,1,4);
        int memory=integer(opts,"memory-mib",128,1,1024);
        long lower=Long.parseLong(opts.getOrDefault("lower-count","1"));
        if (lower<=0) throw new IllegalArgumentException("--lower-count must be positive.");
        if ((long)memory*1048576>Runtime.getRuntime().maxMemory()*3/4)
            throw new IllegalArgumentException("Reduce --memory-mib or increase the Java heap (-Xmx).");
        Path dbFile=dir.resolve("counts.jf");
        JellyfishCounter.Stats stats;
        try (var counter=new JellyfishCounter(dir,k,memory)) {
            summarize(JellyfishWords.windows(ref,k,(id,start,key)->counter.add(key)),meta,alerts);
            stats=counter.finish(dbFile,lower,width);
        }
        if (stats.stored()>0) try (var check=JellyfishDatabase.open(dbFile)) {
            check.verify();
            if (check.records()!=stats.stored() || check.k()!=k || check.counterBytes()!=width)
                throw new IOException("The output database failed readback.");
        }
        meta.put("k",k);
        meta.put("canonical",true);
        meta.put("lower_count",lower);
        meta.put("counter_bytes",width);
        meta.put("initial_runs",stats.runs());
        meta.put("stored",stats.stored());
        Files.writeString(dir.resolve("stats.tsv"),
                "k\tcounter_bytes\tlower_count\ttotal\tdistinct\tunique\tmax_count\tstored\tclipped\n"
                +k+"\t"+width+"\t"+lower+"\t"+stats.total()+"\t"+stats.distinct()+"\t"+stats.unique()
                +"\t"+stats.maxCount()+"\t"+stats.stored()+"\t"+stats.clipped()+"\n");
        if (stats.clipped()>0) alerts.add("SATURATED COUNTS. "+stats.clipped()+" words exceeded the counter width. Increase --out-counter-len for larger exact counts.");
        if (lower>1) alerts.add("FILTERED. Counts below "+lower+" were omitted. A raw zero can mean an omitted word.");
        return stats.stored();
    }

    private static long query(JellyfishDatabase db, Path input, Path dir, Map<String,Object> meta,
                              List<String> alerts) throws IOException {
        long[] rows={0}, missing={0};
        try (var writer=Files.newBufferedWriter(dir.resolve("query.tsv"))) {
            writer.write("id\tstart0\tcanonical_kmer\traw_count\n");
            summarize(JellyfishWords.windows(input,db.k(),(id,start,key)->{
                long value=db.count(key);
                if (value==0) missing[0]++;
                writer.write(id+"\t"+start+"\t"+JellyfishWords.decode(key,db.k())+"\t"+value+"\n");
                rows[0]++;
            }),meta,alerts);
        }
        meta.put("query_windows",rows[0]);
        meta.put("unstored_windows",missing[0]);
        if (missing[0]>0) alerts.add("RAW ZERO. "+missing[0]+" windows have no stored key. Check assembly and database filters.");
        return rows[0];
    }

    private static long locus(JellyfishDatabase db, Map<String,Path> inputs, Path dir, Map<String,Object> meta,
                              List<String> alerts) throws IOException {
        Path locus=inputs.get("locus"), haplotypes=inputs.get("haplotypes"), expected=inputs.get("compare");
        if (expected!=null && haplotypes==null) throw new IllegalArgumentException("--compare requires --haplotypes.");
        Path table=dir.resolve("locus.tsv");
        var stats=JellyfishLocus.write(db,locus,haplotypes,table);
        meta.put("rows",stats.rows());
        meta.put("haplotypes",stats.haplotypes());
        meta.put("ambiguous_windows",stats.maskedWindows());
        meta.put("unstored_windows",stats.absentWindows());
        meta.put("saturated_windows",stats.saturatedWindows());
        meta.put("inconsistent_keys",stats.inconsistentKeys());
        if (stats.inconsistentKeys()>0) alerts.add("REFERENCE MISMATCH. "+stats.inconsistentKeys()
                +" keys have more local occurrences than effective genome counts. Subtraction was clamped to zero. Check the assembly and filters before use.");
        if (stats.maskedWindows()>0) alerts.add("MASKED REFERENCE. Locityper substitutes A for ambiguous bases and sets affected reference window counts to zero.");
        if (stats.absentWindows()>0) alerts.add("ABSENT KEYS. Locityper uses one for unmasked windows with no stored count. Raw counts remain zero.");
        if (stats.saturatedWindows()>0) alerts.add("SATURATED WINDOWS. Locityper preserves the maximum counter as a sentinel during subtraction.");
        if (haplotypes!=null) {
            Path panel=dir.resolve("kmers.bin.lz4");
            JellyfishPanel.write(haplotypes,table,panel,db.k(),db.counterBytes());
            if (expected!=null) {
                JellyfishPanel.compare(expected,panel);
                meta.put("verified_decompressed_panel",true);
            }
        }
        return stats.rows();
    }
}
