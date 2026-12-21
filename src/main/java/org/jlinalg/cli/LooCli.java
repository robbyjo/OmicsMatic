/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

final class LooCli {
    private LooCli() {}

    private static final String HELP = """
            loo compare --files FILE[,FILE...] --names NAME[,NAME...] [--chains N] --out NEW
              TSV columns id, optional r_eff, then pointwise log likelihoods, one column per draw.
              Use the same observation order across models. For MCMC put equal chains end to end
              and set --chains, or supply r_eff. Otherwise independent draws are assumed.
            loo model --out NEW
              Emit r051.stan. Compile with CmdStan before using --executable.
            loo r051 --input height.tsv (--executable FILE | --draws FILE) --out NEW
              Columns id female_beta female_se male_beta male_se on the standardized genotype scale.
              Fits the three chromosome X variance priors or scores previous posterior draws.
              Sampling defaults --chains 4 --warmup 2000 --samples 2000 --seed 365 --timeout 3600
              Increase --adapt-delta (default 0.9) to reduce divergences, for example 0.99.
              Timeout is in seconds per chain. See docs/literature/loo.md and check WARNINGS.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var keys = switch (op) {
                case "compare" -> Set.of("out","files","names","chains");
                case "model" -> Set.of("out");
                case "r051" -> Set.of("out","input","executable","draws","chains","samples","warmup","seed","timeout","adapt-delta");
                default -> throw new IllegalArgumentException("Choose compare, model or r051");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return execute("loo",op,o,out,err,(dir,m,w) -> {
                if (op.equals("model")) {
                    Files.writeString(dir.resolve("r051.stan"),LooStan.model());
                    return;
                }
                var fits = new ArrayList<LooAnalysis.Scorer>();
                try (var writer = LooAnalysis.pointwise(dir)) {
                    if (op.equals("compare")) read(o,m,w,writer,fits);
                    else LooMixture.analyze(o,dir,m,w,writer,fits);
                }
                LooAnalysis.compare(dir,fits,w);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See loo --help.");
            return 2;
        }
    }

    private static void read(Map<String,String> o, Map<String,Object> m, List<String> warnings,
                             TableWriter writer, List<LooAnalysis.Scorer> fits) throws IOException {
        String[] files = FollowupSupport.required(o,"files").split(",",-1);
        String[] names = FollowupSupport.required(o,"names").split(",",-1);
        if (files.length!=names.length || Set.copyOf(Arrays.asList(names)).size()!=names.length)
            throw new IOException("Use one distinct name per file");
        int chains = o.containsKey("chains") ? positive(o.get("chains"),"chains") : 0;
        if (chains>0) m.put("chains",chains);
        for (int i=0; i<files.length; i++) {
            if (names[i].isBlank() || files[i].isBlank()) throw new IOException("Supply nonempty names and paths");
            var pin = Pin.read(Path.of(files[i]).toAbsolutePath().normalize());
            m.put("file_"+(i+1)+"_sha256",pin.sha256());
            try (var table = open(pin.path(),"id")) {
                var h = table.getHeaderNames();
                boolean supplied = h.contains("r_eff");
                int first = supplied ? 2 : 1;
                if (!h.get(0).equals("id") || (supplied && (!h.get(1).equals("r_eff") || chains!=0))
                        || h.size()-first<2)
                    throw new IOException("Use id, optional r_eff and at least two draw columns. Omit --chains with r_eff");
                if (!supplied && chains==0)
                    warnings.add(names[i]+" assumes independent draws. For MCMC supply --chains or a column r_eff.");
                var scorer = new LooAnalysis.Scorer(names[i],h.size()-first,writer);
                fits.add(scorer);
                for (var row : table) {
                    String id = field(row,"id");
                    double[] ll = new double[scorer.draws];
                    for (int j=0; j<ll.length; j++) ll[j] = number(row.get(first+j),h.get(first+j));
                    double eff = supplied ? number(row.get(1),"r_eff")
                            : chains>0 ? LooAnalysis.efficiency(ll,chains) : 1;
                    scorer.add(id,ll,eff);
                }
            }
            pin.check();
        }
    }
}
