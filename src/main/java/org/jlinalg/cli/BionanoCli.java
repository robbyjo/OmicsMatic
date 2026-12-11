/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

final class BionanoCli {
    private BionanoCli() { }

    private interface Analysis {
        void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception;
    }
    private record Command(String help, Set<String> options, Analysis analysis) { }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log")).toArray(String[]::new);
        Set<String> help = Set.of("help","--help","-h");
        if (args.length == 0 || help.contains(args[0])) {
            out.println("""
                    bionano normalize-coverage  Normalize query label depth against matched human control maps
                    bionano cnv-review          Review copy-number calls and their underlying per-label measurements
                    bionano smap-review         Review structural-variant calls from an optical mapping SMAP
                    bionano smap-to-vcf         Run Bionano's original open-source converter on human maps
                    Use bionano OPERATION --help for inputs and outputs.""");
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args,1,args.length);
        if (operation.equals("smap-review")) return BionanoSmapReview.run(tail,out,err);
        try {
            Command command = switch (operation) {
                case "cnv-review" -> new Command(BionanoCnvReview.HELP,
                        Set.of("input","out","labels","min-confidence","max-mask-fraction","exclude-masked"),BionanoCnvReview::run);
                case "normalize-coverage" -> new Command(BionanoCoverage.HELP,Set.of("input","out","controls"),BionanoCoverage::run);
                case "smap-to-vcf" -> new Command(BionanoVcf.HELP,
                        Set.of("input","out","reference","xmap","accession","sample","experiment-id","python","script","timeout-seconds"),
                        BionanoVcf::run);
                default -> throw new IllegalArgumentException("Unknown Bionano operation " + operation);
            };
            if (tail.length == 0 || (tail.length == 1 && help.contains(tail[0]))) {
                out.print(command.help);
                return 0;
            }
            var options = FollowupSupport.options(tail,command.options);
            return VariantScoreAnalysis.execute("Bionano",operation,options,out,err,
                    (dir,manifest,warnings) -> command.analysis.run(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bionano --help.");
            return 2;
        }
    }
}
