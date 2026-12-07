/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Public native STAAR commands. A failed combination publishes diagnostics only. */
final class StaarNative {
    private StaarNative() {}
    static final String HELP="""
        staar score-test --scores TSV --covariance TSV --model gaussian|binomial|mixed --out NEW
            [--gene NAME --mask NAME --rare-maf 0.01 --min-variants 2] [--residual-df N]
            Scores: variant_id, score, maf, mac, then optional PHRED columns. Covariance: variant_id, named columns.
            Use minor-allele scores and their full null covariance. An unrelated Gaussian fit requires n - rank(X).
        staar combine-components --components TSV --out NEW
            Accepts components.tsv from the original or the native test, including multiple gene/mask sets.
        staar correct-masks --results TSV --out NEW [--alpha 0.05 --tested-genes N --trait-label NAME]
            P154 input: gene, mask, pval, EAC and optional trait. Uses the observed testable genes per trait by default.
            Set --tested-genes 19388 to use the denominator reported in the paper.
            A certified lower bound can replace exact EAC via --eac-lower-bound-column NAME if all rows are at least 10.
        """;
    static boolean supports(String op) {return Set.of("score-test","combine-components","correct-masks").contains(op);}
    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            String op=args[0];
            var allowed=new HashSet<>(switch (op) {
                case "score-test" -> Set.of("scores","covariance","model","gene","mask","rare-maf","min-variants","residual-df");
                case "combine-components" -> Set.of("components");
                case "correct-masks" -> Set.of("results","alpha","tested-genes","trait-label","eac-lower-bound-column");
                default -> throw new IllegalArgumentException("Unknown STAAR command "+op);
            });
            allowed.add("out");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code={0};
            List<String> warnings=new ArrayList<>();
            FollowupSupport.externalTransaction(o,"staar "+op,(dir,manifest)->{
                Path products=Files.createDirectory(dir.resolve("products"));
                try {
                    Map<String,String> hashes=new TreeMap<>();
                    for (String key:List.of("scores","covariance","components","results"))
                        if (o.containsKey(key)) hashes.put(key,FollowupSupport.hash(DexSeqTables.input(o,key)));
                    manifest.put("input_sha256",hashes); manifest.put("staar_source_commit",StaarScoreTest.SOURCE);
                    switch (op) {
                        case "score-test" -> StaarScoreInputs.run(o,products,manifest,warnings);
                        case "combine-components" -> StaarComponents.combine(DexSeqTables.input(o,"components"),products,warnings);
                        case "correct-masks" -> StaarMaskCorrection.run(o,products,manifest,warnings);
                    }
                } catch (NoSuchFileException e) {
                    code[0]=3; warnings.add("SKIP3. Missing input "+e.getFile()+". Restore the named input and rerun with a new --out.");
                } catch (IllegalArgumentException | ArithmeticException | IOException e) {
                    code[0]=2; warnings.add("FAIL2. "+e.getMessage()+". Check the input fields and original model, correct the named issue and rerun with a new --out.");
                }
                if (code[0]==0) try (var files=Files.list(products)) {
                    for (Path p:files.toList()) Files.move(p,dir.resolve(p.getFileName()));
                }
                FollowupSupport.removeTree(products);
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# STAAR "+state+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            if (code[0]==0) out.println("Wrote "+op+" results to "+o.get("out"));
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See staar help.");return 2;}
    }
}
