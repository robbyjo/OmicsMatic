/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Interval liftover using existing PAF coordinates. */
public final class RustybamCli {
    private RustybamCli() {}
    static final String HELP="""
            rustybam liftover --bed targets.bed[.gz] --paf existing.paf[.gz] --out NEW
            Map zero-based half-open target BED3/4 intervals to query coordinates.
            Provide an existing PAF with cg:Z: (M, =, X, I, D) and no terminal gaps.
            Native Java subset compared with rustybam 0.1.29. All mappings retained.
            Check requests.tsv for unmapped, clipped or multiple hits and mappings.tsv
            for coordinates. aligned_pairs includes mismatches. See WARNINGS.md.
            NO_RESULT means no mappings. SKIP3 restore inputs. FAIL2 correct options
            or files and retry in a new directory. See docs/literature/rustybam.md.
            """;
    private static final Set<String> OPTIONS=Set.of("bed","paf","out");

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && help(args[0]) ||
                args.length==2 && args[0].equals("liftover") && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings=new ArrayList<String>();
        int[] code={0};
        try {
            if (!args[0].equals("liftover")) throw new IllegalArgumentException("Choose liftover");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            FollowupSupport.externalTransaction(opts,"rustybam "+args[0],(root,manifest)->{
                Path pending=Files.createDirectory(root.resolve("work"));
                String status;
                long count=0;
                try {
                    var bed=AnalysisFileSupport.input(opts,"bed");
                    var paf=AnalysisFileSupport.input(opts,"paf");
                    long mapped=RustybamLiftover.process(bed.path(),paf.path(),pending,warnings);
                    for (var pin : List.of(bed,paf)) {
                        pin.check();
                        if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                            throw new IOException("The input changed during analysis");
                    }
                    manifest.put("bed_sha256",bed.sha256());
                    manifest.put("paf_sha256",paf.sha256());
                    manifest.put("coordinate_profile","rustybam-0.1.29-target-to-query-native");
                    count=mapped;
                    status=count==0 ? "NO_RESULT" : "completed";
                    if (count==0) warnings.add(0,"NO_RESULT. No paired positions. Review requests.tsv and target names.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean missing=ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=missing ? 3 : 2;
                    status=missing ? "skipped" : "failed";
                    warnings.add(0,(missing ? "SKIP3. Restore accessible BED and PAF files. " :
                            "FAIL2. Check BED coordinates, PAF lengths and cg:Z: runs. ")+message(ex)+
                            ". Retry in a new directory.");
                }
                if (code[0]==0) {
                    for (String name : List.of("mappings.tsv","requests.tsv"))
                        Files.move(pending.resolve(name),root.resolve(name));
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status",status);
                manifest.put("output_records",count);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+",\"output_records\":"+count+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# rustybam liftover — "+status+
                        "\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in "+opts.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. "+message(ex)+". See rustybam --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
