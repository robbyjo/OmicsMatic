/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Filter existing reads by length and quality. */
public final class NanoFiltCli {
    private NanoFiltCli() {}
    static final String HELP="""
            nanofilt filter --input reads.fastq[.gz] --out NEW
              [--length 1] [--maxlength 1000000000000] [--quality 0]
              [--minGC 0] [--maxGC 1] [--headcrop 0] [--tailcrop 0]
              [--summary scores.tsv[.gz] --readtype 1D|2D|1D2]
            Native NanoFilt 2.8.0 length and quality decisions for unwrapped FASTQ.
            P217 reports --length 800 --maxlength 1800 --quality 10.
            Compare unrounded quality calculated from mean error probability.
            With --summary, check the original length, ignore GC and fall back to
            FASTQ quality for absent IDs. See decisions.tsv and WARNINGS.md.
            NO_RESULT means no records passed. SKIP3 restore unavailable inputs.
            FAIL2 correct invalid files or options and retry in a new directory.
            See docs/literature/nanofilt.md.
            """;
    private static final Set<String> OPTIONS=Set.of("input","out","length","maxlength","quality",
            "minGC","maxGC","headcrop","tailcrop","summary","readtype");

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && help(args[0]) ||
                args.length==2 && args[0].equals("filter") && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings=new ArrayList<String>();
        int[] code={0};
        try {
            if (!args[0].equals("filter")) throw new IllegalArgumentException("Choose filter");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            FollowupSupport.externalTransaction(opts,"nanofilt "+args[0],(root,manifest)->{
                Path pending=Files.createDirectory(root.resolve("work"));
                String status;
                long count=0;
                try {
                    var settings=NanoFiltFilter.Settings.parse(opts);
                    var input=AnalysisFileSupport.input(opts,"input");
                    var summary=opts.containsKey("summary") ? AnalysisFileSupport.input(opts,"summary") : null;
                    long mapped=NanoFiltFilter.process(settings,input.path(),summary==null ? null : summary.path(),pending,warnings);
                    for (var pin : summary==null ? List.of(input) : List.of(input,summary)) {
                        pin.check();
                        if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                            throw new IOException("The input changed during analysis");
                    }
                    manifest.put("fastq_sha256",input.sha256());
                    if (summary!=null) manifest.put("summary_sha256",summary.sha256());
                    manifest.put("filter_profile","nanofilt-2.8.0-native");
                    manifest.put("quality_mode",summary==null ? "calculated" : settings.readtype());
                    count=mapped;
                    status=count==0 ? "NO_RESULT" : "completed";
                    if (count==0) warnings.add(0,"NO_RESULT. No records passed. Review decisions.tsv and filter settings.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean missing=ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=missing ? 3 : 2;
                    status=missing ? "skipped" : "failed";
                    warnings.add(0,(missing ? "SKIP3. Restore the FASTQ and any requested summary file. " :
                            "FAIL2. Check FASTQ, summary fields and threshold values. ")+message(ex)+
                            ". Retry in a new directory.");
                }
                if (code[0]==0) {
                    for (String name : List.of("filtered.fastq","decisions.tsv","summary.tsv"))
                        Files.move(pending.resolve(name),root.resolve(name));
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status",status);
                manifest.put("output_records",count);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+",\"output_records\":"+count+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# nanofilt filter — "+status+
                        "\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in "+opts.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. "+message(ex)+". See nanofilt --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
