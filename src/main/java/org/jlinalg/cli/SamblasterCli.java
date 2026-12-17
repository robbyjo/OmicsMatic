/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native duplicate marking and removal for query-grouped SAM. */
public final class SamblasterCli {
    private SamblasterCli() {}
    static final String HELP="""
            samblaster remove|mark --input grouped.sam[.gz] --out NEW
              [--max-read-length 500] [--ignore-unmated yes|no] [--accept-dup-marks yes|no]
            Native main-output duplicate handling for SAMBLASTER 0.1.25.
            Keep each QNAME together. The first group wins. Mark sets 0x400 and retains
            every line. Remove excludes duplicate records, including existing flags.
            The release's packed index can conflate different signatures.
            Check WARNINGS.md and analysis-status.json before using alignments.sam.
            SKIP3 restore inputs. FAIL2 correct invalid data or options and retry in NEW.
            NO_RESULT means no output records. See docs/literature/samblaster.md.
            """;
    private static final Set<String> OPTIONS=Set.of("input","out","max-read-length","ignore-unmated","accept-dup-marks");
    private static final Set<String> MODES=Set.of("remove","mark");

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && help(args[0]) ||
                args.length==2 && MODES.contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings=new ArrayList<String>();
        int[] code={0};
        try {
            if (!MODES.contains(args[0])) throw new IllegalArgumentException("Choose remove or mark");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            FollowupSupport.externalTransaction(opts,"samblaster "+args[0],(root,manifest)->{
                Path pending=Files.createDirectory(root.resolve("work"));
                String status;
                long count=0;
                try {
                    int padding=Integer.parseInt(opts.getOrDefault("max-read-length","500"));
                    if (padding<=0 || padding>Integer.MAX_VALUE/2)
                        throw new IOException("Provide a positive --max-read-length within the coordinate range");
                    boolean accept=yes(opts,"accept-dup-marks"), ignore=yes(opts,"ignore-unmated");
                    var pin=AnalysisFileSupport.input(opts,"input");
                    var job=new SamblasterDuplicates(padding,ignore,accept,args[0].equals("remove"));
                    job.process(pin.path(),pending,warnings);
                    pin.check();
                    if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                        throw new IOException("The input changed during analysis");
                    manifest.put("alignment_sha256",pin.sha256());
                    manifest.put("duplicate_profile","samblaster-0.1.25-native");
                    manifest.put("max_read_length",padding);
                    manifest.put("ignore_unmated",ignore);
                    manifest.put("accept_dup_marks",accept);
                    count=job.outputCount();
                    status=count==0 ? "NO_RESULT" : "completed";
                    if (count==0) warnings.add(0,"NO_RESULT. No alignment records remain. Review the input and duplicate flags.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean missing=ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=missing ? 3 : 2;
                    status=missing ? "skipped" : "failed";
                    warnings.add(0,(missing ? "SKIP3. Restore an accessible query-grouped SAM input. " :
                            "FAIL2. Correct the named problem and check grouping and SAM fields. ")+message(ex)+
                            ". Retry in a new directory.");
                }
                if (code[0]==0) {
                    for (String name : List.of("alignments.sam","summary.tsv"))
                        Files.move(pending.resolve(name),root.resolve(name));
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status",status);
                manifest.put("output_records",count);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+",\"output_records\":"+count+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# SAMBLASTER duplicate handling — "+status+
                        "\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in "+opts.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. "+message(ex)+". See samblaster --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static boolean yes(Map<String,String> opts,String key) {
        return switch(opts.getOrDefault(key,"no")) {
            case "yes" -> true;
            case "no" -> false;
            default -> throw new IllegalArgumentException("Set --"+key+" to yes or no");
        };
    }
}
