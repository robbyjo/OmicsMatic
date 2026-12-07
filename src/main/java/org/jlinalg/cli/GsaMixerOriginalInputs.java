/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class GsaMixerOriginalInputs {
    private GsaMixerOriginalInputs() {}
    static Set<String> options(String operation) throws IOException {
        var keys = new HashSet<>(Set.of("out","runtime-dir","timeout-seconds","trait1-file"));
        if (operation.equals("magma")) {
            keys.addAll(Set.of("magma","bfile","gene-loc","set-annot","snp-column","p-column","n-column","window-kb"));
            return keys;
        }
        keys.addAll(Set.of("python","mixer-py","chr2use"));
        switch (operation) {
            case "split" -> { }
            case "prepare-ld" -> {
                keys.remove("trait1-file");
                keys.addAll(Set.of("lib","bim-file","ld-file","exclude-ranges","threads","seed"));
            }
            case "baseline", "full" -> {
                keys.addAll(Set.of("lib","bim-file","loadlib-file","annot-file","go-file","seed","threads","hardprune-r2",
                        "extract","exclude-ranges","adam-epoch","adam-step","go-extend-bp","go-all-genes-label","make-snps-file"));
                if (operation.equals("full")) keys.addAll(Set.of("go-file-test","load-params-file","se-samples","annot-file-test"));
            }
            default -> throw new IOException("Unknown GSA-MiXeR operation " + operation);
        }
        return keys;
    }

    record Plan(List<String> arguments, List<Integer> chromosomes) {}

    static Plan plan(String op, Map<String,String> opts, Map<String,Object> details) throws IOException {
        String chr = opts.getOrDefault("chr2use","1-22");
        String autosome = "(?:[1-9]|1[0-9]|2[0-2])";
        if (!chr.matches(autosome + "(?:-" + autosome + ")?(?:," + autosome + "(?:-" + autosome + ")?)*"))
            throw new IOException("--chr2use expects autosomes 1–22, e.g. 1-22 or 21,22");
        List<Integer> ids = MixerOriginalInputs.chromosomes(chr);
        details.put("chromosomes",ids);
        var hashes = new LinkedHashMap<String,String>();
        details.put("input_sha256",hashes);
        var args = new ArrayList<String>();
        boolean split = op.equals("split");
        boolean prep = op.equals("prepare-ld");
        args.add(split ? "split_sumstats" : "plsa");
        args.addAll(List.of("--out",split ? "original/trait.chr@.sumstats.gz" : "original/model","--chr2use", chr));
        if (split) {
            args.addAll(List.of("--trait1-file",input(opts,"trait1-file",List.of(),hashes)));
            return new Plan(args, ids);
        }
        args.add("--use-complete-tag-indices");
        args.addAll(List.of("--bim-file",input(opts,"bim-file",ids,hashes)));
        if (prep) {
            args.addAll(List.of("--ld-file",input(opts,"ld-file",ids,hashes),"--savelib-file","original/reference.chr@.bin"));
        } else {
            args.add(op.equals("baseline") ? "--gsa-base" : "--gsa-full");
            for (String key : List.of("loadlib-file","trait1-file","annot-file"))
                args.addAll(List.of("--" + key,input(opts,key,ids,hashes)));
            if (opts.containsKey("extract")) args.addAll(List.of("--extract",input(opts,"extract",List.of(),hashes)));
            args.addAll(List.of("--go-file",input(opts,"go-file",List.of(),hashes)));
            if (op.equals("full")) {
                if (opts.containsKey("annot-file-test")) args.addAll(List.of("--annot-file-test",input(opts,"annot-file-test",ids,hashes)));
                args.addAll(List.of("--go-file-test",input(opts,"go-file-test",List.of(),hashes)));
                String baseline = input(opts,"load-params-file",List.of(),hashes);
                var fitted = GsaMixerOriginalResults.model(Path.of(baseline), "baseline", ids);
                // The tagged Python source uses rstrip('.json'), not removesuffix().
                Path snps = Path.of(baseline.replaceFirst("[.json]+$", "") + ".snps.csv");
                MixerOriginalInputs.hashInput(snps,hashes);
                var baselineCounts=GsaMixerOriginalResults.snpTable(snps,ids);
                long total=baselineCounts.values().stream().mapToLong(Long::longValue).sum();
                if (total!=fitted.getAsJsonObject("options").get("num_snp").getAsLong()) throw new IOException("Baseline .snps.csv count differs from its model");
                details.put("baseline_snp_counts",baselineCounts);
                args.addAll(List.of("--load-params-file",baseline));
            }
            if (opts.containsKey("adam-epoch") != opts.containsKey("adam-step"))
                throw new IOException("Supply both --adam-epoch and --adam-step as comma-separated schedules");
            if (opts.containsKey("adam-epoch")) {
                List<String> epochs = schedule(opts.get("adam-epoch"),true);
                List<String> steps = schedule(opts.get("adam-step"),false);
                if (epochs.size() != steps.size()) throw new IOException("ADAM epoch and step schedules have different lengths");
                args.add("--adam-epoch"); args.addAll(epochs);
                args.add("--adam-step"); args.addAll(steps);
            }
            if (opts.containsKey("hardprune-r2")) {
                double r2=FollowupSupport.number(opts,"hardprune-r2",0);
                if (r2 <= 0 || r2 > 1) throw new IOException("--hardprune-r2 must be in (0,1]");
                args.addAll(List.of("--hardprune-r2",opts.get("hardprune-r2")));
            }
            if (opts.containsKey("go-all-genes-label")) {
                String label = FollowupSupport.required(opts,"go-all-genes-label");
                if (label.equals("base")) throw new IOException("The calibration gene set cannot be base");
                args.addAll(List.of("--go-all-genes-label",label));
            }
            if (FollowupSupport.bool(opts,"make-snps-file",false)) args.add("--make-snps-file");
        }
        if (opts.containsKey("exclude-ranges") || prep) {
            String ranges = opts.getOrDefault("exclude-ranges","[]");
            args.add("--exclude-ranges");
            for (String value : ranges.split(",",-1)) {
                if (!value.matches("(?i)MHC|APOE|\\[\\]|(?:chr)?[0-9]+:[0-9]+-[0-9]+(?:KB|MB)?"))
                    throw new IOException("Invalid --exclude-ranges " + value + ". Use MHC, APOE, [], or chromosome:from-to intervals");
                args.add(value);
            }
        }
        for (String key : List.of("seed","threads","go-extend-bp","se-samples")) {
            if (opts.containsKey(key)) {
                int min = key.equals("threads") ? 1 : 0;
                int v=FollowupSupport.integer(opts,key,min,min,Integer.MAX_VALUE);
                args.addAll(List.of("--"+key,Integer.toString(v)));
            }
        }
        return new Plan(args,ids);
    }

    private static List<String> schedule(String raw, boolean integer) throws IOException {
        var values = new ArrayList<String>();
        for (String value : raw.split(",",-1)) {
            double n = integer ? Integer.parseInt(value) : Double.parseDouble(value);
            if (!Double.isFinite(n) || n <= 0) throw new IOException("ADAM schedules require positive finite values");
            values.add(value);
        }
        return values;
    }

    static String input(Map<String,String> opts, String key, List<Integer> ids, Map<String,String> hashes) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        String pattern = path.toString();
        if (ids.isEmpty() || !pattern.contains("@")) {
            MixerOriginalInputs.hashInput(path,hashes);
        } else {
            for (int id : ids) MixerOriginalInputs.hashInput(Path.of(pattern.replace("@",Integer.toString(id))),hashes);
        }
        return pattern;
    }
}
