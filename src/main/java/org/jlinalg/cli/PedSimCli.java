/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.random.MersenneTwister;

/** Human autosomal pedigree IBD truth and the P078 marker-grid comparison. */
final class PedSimCli {
    private static final String HELP="""
            ped-sim simulate --pedigree FILE --pairs FILE --map FILE (--poisson | --interference FILE)
              --replicates N --seed INTEGER --out NEW
            Pedigree TSV has id, father, mother; 0 denotes an unknown parent. Pairs TSV has id1, id2.
            The unheaded map is chromosome bp cM, or chromosome bp male_cM female_cM.
            The unheaded interference table is chromosome nu_male p_male nu_female p_female.
            Reports truth.tsv with inclusive physical coordinates and sex-averaged cM for IBD1/IBD2,
            plus pair-summary.tsv including zero-sharing pairs. Java and upstream use independent RNGs.
            ped-sim summarize --segments FILE --format native|original --markers FILE [--merge-adjacent]
              [--universe FILE] --out NEW
            Applies the P078 strict SNP density and length filters. Supply the Eigenstrat SNP file or
            chromosome/morgan TSV. Optional universe TSV has replicate, id1, id2 and records zero pairs.
            Use adjacency merging for designated inputs such as full siblings. See docs/literature/ped-sim/NATIVE.md.
            ped-sim simulate-original --help describes the original .def-file simulation.
            """;
    private PedSimCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0]; var tail=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("simulate-original")) return PedSimOriginal.run(op,tail,out,err);
        if (!Set.of("simulate","summarize").contains(op)) {err.println("FAIL2. Choose ped-sim simulate, summarize or simulate-original.");return 2;}
        if (tail.length==1 && Set.of("help","--help","-h").contains(tail[0])) {out.print(HELP);return 0;}
        try {
            var flags=new ArrayList<>(List.of(tail));
            boolean simulation=op.equals("simulate");
            String switchName=simulation ? "--poisson" : "--merge-adjacent";
            boolean enabled=flags.remove(switchName);
            Set<String> keys=simulation ? Set.of("pedigree","pairs","map","interference","replicates","seed","out")
                    : Set.of("segments","format","markers","universe","out");
            var opts=FollowupSupport.options(flags.toArray(String[]::new),keys);
            return VariantScoreAnalysis.execute("ped-sim",op,opts,out,err,(dir,manifest,warnings)->{
                var inputs=new LinkedHashMap<Path,String>();
                for(String key:simulation ? List.of("pedigree","pairs","map","interference") : List.of("segments","markers","universe"))
                    if (opts.containsKey(key)) {Path path=Path.of(opts.get(key));inputs.put(path,FollowupSupport.hash(path));manifest.put(key+"_sha256",inputs.get(path));}
                if (simulation) simulate(opts,enabled,dir,manifest);
                else PedSimStudySummary.run(opts,enabled,dir,manifest,warnings);
                for(var e:inputs.entrySet()) if (!FollowupSupport.hash(e.getKey()).equals(e.getValue())) throw new IOException("An input changed during the operation.");
            });
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See ped-sim --help.");return 2;}
    }

    private static void simulate(Map<String,String> opts,boolean poisson,Path dir,Map<String,Object> m) throws Exception {
        if (poisson==opts.containsKey("interference")) throw new IOException("Select exactly one of --poisson and --interference FILE.");
        int replicates=Integer.parseInt(FollowupSupport.required(opts,"replicates"));
        if (replicates<1) throw new IOException("Use a positive replicate count.");
        long seed=Long.parseLong(FollowupSupport.required(opts,"seed"));
        var rng=new MersenneTwister(seed);
        var family=PedSimDrop.family(Path.of(FollowupSupport.required(opts,"pedigree")));
        var pairs=PedSimDrop.pairs(Path.of(FollowupSupport.required(opts,"pairs")),family);
        var maps=PedSimMap.read(Path.of(FollowupSupport.required(opts,"map")),
                poisson ? null : Path.of(opts.get("interference")),rng);
        long total=0;
        try(var truth=VariantScoreAnalysis.output(dir,"truth.tsv","replicate","id1","id2","chromosome","start_bp","end_bp",
                    "state","start_cm","end_cm","length_cm");
            var summary=VariantScoreAnalysis.output(dir,"pair-summary.tsv","replicate","id1","id2","segments_ibd1",
                    "segments_ibd2","cm_ibd1","cm_ibd2","occupied_cm")) {
            for(int rep=0;rep<replicates;rep++) {
                int[][] counts=new int[pairs.size()][2];double[][] lengths=new double[pairs.size()][2];
                for(var map:maps) {
                    var genome=PedSimDrop.chromosome(family,map,rng);
                    for(int i=0;i<pairs.size();i++) {
                        var pair=pairs.get(i);
                        for(var seg:PedSimDrop.shared(genome[pair.left()],genome[pair.right()],map.first(),map.last())) {
                            double begin=map.reportCm(seg.begin()),end=map.reportCm(seg.end()),length=end-begin;
                            truth.printRecord(rep+1,pair.first(),pair.second(),map.name,seg.begin(),seg.end(),"IBD"+seg.copies(),begin,end,length);
                            counts[i][seg.copies()-1]++;lengths[i][seg.copies()-1]+=length;total++;
                        }
                    }
                }
                for(int i=0;i<pairs.size();i++) {
                    var pair=pairs.get(i);
                    summary.printRecord(rep+1,pair.first(),pair.second(),counts[i][0],counts[i][1],lengths[i][0],lengths[i][1],lengths[i][0]+lengths[i][1]);
                }
            }
        }
        m.put("seed",seed);m.put("replicates",replicates);m.put("rng","Apache Commons Math MersenneTwister(long)");
        m.put("recombination",poisson ? "Poisson" : "stationary Housworth-Stahl gamma chiasma renewal and escape");
        m.put("chromosomes",maps.stream().map(x->x.name).toList());m.put("individuals",family.members().size());
        m.put("pairs",pairs.size());m.put("truth_segments",total);
    }
}
