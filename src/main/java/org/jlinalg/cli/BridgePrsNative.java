/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native locus estimation and scoring for the published BridgePRS workflow. */
final class BridgePrsNative {
    private BridgePrsNative() {}
    static final String HELP="""
        bridgeprs fit-locus --variants TSV (--ld TSV | --bfile PREFIX [--keep FID_IID]) [--lambda 1 --s 1] --out NEW
        bridgeprs transfer-locus --prior FIT_DIR --variants TSV (--ld TSV | --bfile PREFIX [--keep FID_IID])
          [--prior-weight 1 --strand-check false] --out NEW
        Variant columns: snp effect.allele ref.allele beta; add af when supplying a named dosage covariance matrix.
        bridgeprs score-weights --bfile PREFIX (--weights FILE | --models MANIFEST) [--ignore-dup-ids false] --out NEW
        Models use snp effect.allele ref.allele effect. Manifest columns: model and file separated by a tab.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            Set<String> allowed=switch(args[0]) {
                case "fit-locus" -> Set.of("variants","ld","bfile","keep","lambda","s","strand-check","out");
                case "transfer-locus" -> Set.of("variants","ld","bfile","keep","prior","prior-weight","strand-check","out");
                case "score-weights" -> Set.of("bfile","weights","models","ignore-dup-ids","out");
                default -> throw new IOException("Unknown BridgePRS operation "+args[0]);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"bridgeprs-"+args[0],(stage,manifest)->{
                var warnings=new ArrayList<String>();
                try {
                    var audit=args[0].equals("score-weights")?BridgePrsScores.run(opts,stage,warnings)
                            :BridgePrsPosterior.run(args[0].equals("transfer-locus"),opts,stage,warnings);
                    manifest.put("analysis",audit);
                } catch(NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. Missing input "+missing.getFile()+". Restore that file and rerun with a fresh --out.");
                } catch(Exception invalid) {
                    code[0]=2;warnings.add("FAIL2. "+invalid.getMessage()+". Inspect the supplied variant, allele and model inputs, then rerun with a fresh --out.");
                }
                if(code[0]!=0) for(String name:List.of("weights.tsv","precision.tsv","scores.tsv","model-coverage.tsv"))
                    Files.deleteIfExists(stage.resolve(name));
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",warnings);
                if(!warnings.isEmpty())Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("operation",args[0],"status",status,"exit_code",code[0]))+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if(Files.isRegularFile(dest.resolve("WARNINGS.md")))err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0)out.println("Wrote BridgePRS "+args[0]+" results to "+dest);
            return code[0];
        } catch(Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See bridgeprs --help.");return 2;
        }
    }
}
