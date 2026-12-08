/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

final class PopvCli {
    static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').get();
    static final String HELP = """
        popv consensus --predictions TSV --methods COL1,COL2,... --out NEW [--cell-column cell_id]
            Vote on classifier labels. Use OnClass seen labels for the plain majority.
        popv ontology-vote --predictions TSV --methods COL1,COL2,... --ontology FILE.obo --out NEW
            Vote on full predictions and OnClass ancestors. Optional --onclass-column popv_onclass_prediction.
        popv ontology-parent --predictions TSV --methods COL1,COL2,... --ontology FILE.obo --out NEW
            Find the most specific consensus ancestor. Optional --allowed-errors 2.
            Both ontology operations accept --cell-column and --ancestor-order TSV (label,ancestor)
            for exact reproduction of tied terms from the original Python graph traversal.
        """ + PopvOntology.HELP + PopvClassifiers.HELP + PopvOriginal.HELP;

    static Path input(Map<String,String> options, String key, Map<String,Object> manifest) throws IOException {
        Path path=Path.of(FollowupSupport.required(options,key));
        manifest.put(key+"_sha256",FollowupSupport.hash(path));
        return path;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return PopvOriginal.run(op,rest,out,err);
        if (rest.length==1 && rest[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            Set<String> keys=switch(op) {
                case "consensus" -> Set.of("out","predictions","methods","cell-column");
                case "ontology-vote" -> Set.of("out","predictions","methods","cell-column","ontology","ancestor-order","onclass-column");
                case "ontology-parent" -> Set.of("out","predictions","methods","cell-column","ontology","ancestor-order","allowed-errors");
                case "evaluate-ontology" -> Set.of("out","labels","ontology","unknown");
                case "predict-svm","predict-forest" -> Set.of("out","model","expression","cell-column");
                default -> throw new IllegalArgumentException("Unknown popV operation "+op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("popV",op,options,out,err,(work,manifest,warnings)->{
                switch(op) {
                    case "evaluate-ontology" -> PopvOntology.run(options,work,manifest,warnings);
                    case "predict-svm","predict-forest" -> PopvClassifiers.run(op,options,work,manifest);
                    default -> PopvVoting.run(op,options,work,manifest,warnings);
                }
            });
        } catch(IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See popv --help.");return 2;
        }
    }
}
