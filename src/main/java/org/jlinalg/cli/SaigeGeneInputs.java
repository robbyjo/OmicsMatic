/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.SaigeGrmInputs.*;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Typed complete-cohort PLINK inputs for the original gene estimator. */
final class SaigeGeneInputs {
    private SaigeGeneInputs() { }

    record Spec(SaigeSingleInputs.Spec structural, Path groupFile,
                SaigeGeneMasks.Settings masks, boolean burden, boolean allowUnmatched,
                int maxGroups, long maxOccurrences, long maxGroupCells, long maxAuditCells,
                int groupsPerChunk, int covarianceChunk) { }
    record Prepared(Spec spec, SaigeSingleInputs.Prepared structural, Path groupFile,
                    SaigeGeneGroups.Parsed groups, Map<Path,String> immutable) {
        Prepared { immutable = Map.copyOf(immutable); }
        void verify() throws IOException {
            structural.verify();
            for (var row : immutable.entrySet())
                if (!FollowupSupport.hash(row.getKey()).equals(row.getValue()))
                    throw new IOException("Original gene-file input changed: " + row.getKey());
        }
    }

    static Spec read(Path recipe) throws Exception {
        recipe = recipe.toAbsolutePath().normalize();
        if (!Files.isRegularFile(recipe) || Files.size(recipe) > 2L * 1048576)
            throw new IOException("Require a UTF8 gene recipe at most2MiB");
        byte[] raw = Files.readAllBytes(recipe);
        Map<?,?> root = map(SimpleJson.parse(StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(raw)).toString()));
        String recipeHash = HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(raw));
        keys(root, Set.of("version", "operation", "model_bundle", "genotypes", "genotype_coding",
                "assembly", "chromosome", "allele_order", "cohort", "qc", "method", "groups", "resources"));
        whole(root, "version", 1, 1);
        if (!text(root,"operation").equals("gene")
                || !text(root,"genotype_coding").equals("diploid-autosomal-plink-bed"))
            throw new IOException("Require operation=gene and explicit diploid-autosomal-plink-bed coding");
        String assembly = text(root,"assembly"), chromosome = text(root,"chromosome");
        if (assembly.chars().anyMatch(Character::isISOControl)
                || !java.util.stream.IntStream.rangeClosed(1,22).mapToObj(String::valueOf).toList().contains(chromosome))
            throw new IOException("Require a literal assembly declaration and exact autosome 1..22");
        SaigeGenotypes.AlleleOrder order = switch (text(root,"allele_order")) {
            case "alt-first" -> SaigeGenotypes.AlleleOrder.ALT_FIRST;
            case "ref-first" -> SaigeGenotypes.AlleleOrder.REF_FIRST;
            default -> throw new IOException("Declare original PLINK alt-first or ref-first allele order");
        };
        Map<?,?> cohort = map(root.get("cohort")); keys(cohort,Set.of("extra_genotyped_samples"));
        String extras = text(cohort,"extra_genotyped_samples");
        if (!Set.of("error","allow-with-ledger").contains(extras))
            throw new IOException("Declare extra_genotyped_samples=error|allow-with-ledger; every model IID is mandatory");
        Map<?,?> qc = map(root.get("qc"));
        keys(qc,Set.of("min_maf","min_mac","max_missing","imputation","invalid_marker_policy","dosage_zero_cutoff","dosage_zero_max_mac"));
        double minMaf = number(qc,"min_maf",0,.5), minMac = number(qc,"min_mac",Double.MIN_NORMAL,2000000),
                missing = number(qc,"max_missing",0,1), zero = number(qc,"dosage_zero_cutoff",0,2),
                zeroMac = number(qc,"dosage_zero_max_mac",0,2000000);
        if (!text(qc,"invalid_marker_policy").equals("error"))
            throw new IOException("This gene profile requires invalid_marker_policy=error for all-missing/unresolved-allele markers; no original input is repaired");
        SaigeGenotypes.Missing imputation = switch(text(qc,"imputation")) {
            case "best_guess" -> SaigeGenotypes.Missing.BEST_GUESS;
            case "mean" -> SaigeGenotypes.Missing.MEAN;
            case "major-homozygote" -> SaigeGenotypes.Missing.MAJOR_HOMOZYGOTE;
            default -> throw new IOException("Declare best_guess,mean or major-homozygote imputation");
        };
        Map<?,?> method = map(root.get("method"));
        keys(method,Set.of("test","spa_cutoff","resampling_max_mac","non_estimable"));
        String test = text(method,"test"), unreportable = text(method,"non_estimable");
        if (!Set.of("skato","burden").contains(test) || !Set.of("error","retain-with-ledger").contains(unreportable))
            throw new IOException("Declare gene test=skato|burden and non_estimable=error|retain-with-ledger");
        double spa = number(method,"spa_cutoff",0,100), er = number(method,"resampling_max_mac",0,1000000);
        Map<?,?> groups = map(root.get("groups"));
        keys(groups,Set.of("file","annotation_masks","max_mafs","collapse_max_mac","weights","min_burden_mac","unmatched_members"));
        if (!(groups.get("annotation_masks") instanceof List<?> annotations)
                || !(groups.get("max_mafs") instanceof List<?> mafs))
            throw new IOException("Require explicit ordered annotation_masks and max_mafs arrays");
        var labels = new ArrayList<String>();
        for (Object value : annotations) {
            if (!(value instanceof String label)) throw new IOException("Annotation masks must be literal strings");
            labels.add(label);
        }
        var maximums = new ArrayList<Double>();
        for (Object value : mafs) {
            if (!(value instanceof Number n)) throw new IOException("MAF bounds must be numeric");
            maximums.add(n.doubleValue());
        }
        SaigeGeneMasks.Weights weights = switch(text(groups,"weights")) {
            case "beta-1-25" -> SaigeGeneMasks.Weights.BETA_1_25;
            case "equal" -> SaigeGeneMasks.Weights.EQUAL;
            case "custom-nonnegative" -> SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE;
            default -> throw new IOException("Declare beta-1-25,equal or custom-nonnegative weights; signed weights remain outside the qualified numerical profile");
        };
        String unmatched = text(groups,"unmatched_members");
        if (!Set.of("error","allow-with-ledger").contains(unmatched))
            throw new IOException("Declare unmatched_members=error|allow-with-ledger for original BIM-ID matching");
        var masks = new SaigeGeneMasks.Settings(labels,maximums,minMaf,minMac,missing,
                number(groups,"collapse_max_mac",0,2000000),weights,zero,zeroMac,
                number(groups,"min_burden_mac",0,2000000));
        Map<?,?> resources = map(root.get("resources"));
        keys(resources,Set.of("threads","variants_per_chunk","groups_per_chunk","covariance_markers_per_chunk",
                "max_samples","max_variants","max_input_bytes","max_genotype_cells","max_model_cells","max_result_bytes",
                "max_groups","max_variant_occurrences","max_group_genotype_cells","max_audit_genotype_cells"));
        int threads = (int)whole(resources,"threads",1,64), chunk = (int)whole(resources,"variants_per_chunk",1,1000000),
                samples = (int)whole(resources,"max_samples",1,1000000), variants = (int)whole(resources,"max_variants",1,5000000);
        long bytes = whole(resources,"max_input_bytes",1,64L*1024*1073741824), cells = whole(resources,"max_genotype_cells",1,10000000000000L),
                modelCells = whole(resources,"max_model_cells",1,20000000), results = whole(resources,"max_result_bytes",1,16L*1073741824);
        // Reuse only whole-input staging/cohort/allele calculations. Its QC is
        // explicitly neutral. The actual gene QC is post-imputation and lives
        // in gene-variant-ledger.tsv and SaigeGeneMasks, not the single-marker ledger.
        var structural = new SaigeSingleInputs.Spec(recipe,recipeHash,root,
                resolve(recipe,text(root,"model_bundle")),resolve(recipe,text(root,"genotypes")),assembly,chromosome,
                order,imputation,0,0,1,zero,zeroMac,extras.equals("allow-with-ledger"),false,
                unreportable.equals("retain-with-ledger"),false,.05,spa,false,false,er,chunk,threads,
                samples,variants,bytes,cells,modelCells,results);
        return new Spec(structural,resolve(recipe,text(groups,"file")),masks,test.equals("burden"),
                unmatched.equals("allow-with-ledger"),(int)whole(resources,"max_groups",1,1000000),
                whole(resources,"max_variant_occurrences",1,100000000),whole(resources,"max_group_genotype_cells",1,100000000),
                whole(resources,"max_audit_genotype_cells",1,10000000000000L),
                (int)whole(resources,"groups_per_chunk",1,10000),(int)whole(resources,"covariance_markers_per_chunk",1,10000));
    }

    static Prepared prepare(Spec spec,Path work,SaigeRuntime.Context runtime) throws Exception {
        var structural = SaigeSingleInputs.prepare(spec.structural(),work,runtime);
        Files.move(work.resolve("variant-ledger.tsv"),work.resolve("structural-variant-ledger.tsv"));
        Path target = work.resolve("inputs/original.groups");
        if (!Files.isRegularFile(spec.groupFile(),LinkOption.NOFOLLOW_LINKS)
                || Files.size(spec.groupFile()) > spec.structural().maxBytes())
            throw new IOException("Original gene file missing,linked or larger than max_input_bytes");
        String hash = FollowupSupport.hash(spec.groupFile()); Files.copy(spec.groupFile(),target);
        if (!hash.equals(FollowupSupport.hash(target))) throw new IOException("Original gene file changed during whole-file snapshot");
        var groups = SaigeGeneGroups.read(target,new SaigeGeneGroups.Limits(spec.structural().maxBytes(),
                spec.structural().maxBytes(),16*1048576,spec.maxGroups(),spec.maxOccurrences()),() -> {});
        if (groups.groups().isEmpty()) throw new IOException("Empty whole original gene population; no analysis admitted");
        if (groups.weighted() != (spec.masks().weights() == SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE)
                && spec.masks().weights() != SaigeGeneMasks.Weights.EQUAL)
            throw new IOException("Original group weight layout differs from explicit weighting choice; no weight line removed or invented");
        var names = new HashSet<String>();
        long maskCells = Math.multiplyExact(Math.multiplyExact((long)spec.masks().annotations().size(),spec.masks().maximumMafs().size()),structural.model().ids().size());
        if (maskCells > spec.maxGroupCells() || Math.multiplyExact((long)spec.covarianceChunk(),structural.model().ids().size()) > spec.maxGroupCells())
            throw new IOException("Whole original gene covariance/mask allocation exceeds max_group_genotype_cells; no masks or participants dropped");
        for (var group : groups.groups()) {
            if (!names.add(group.name()) || new HashSet<>(group.variants()).size() != group.variants().size())
                throw new IOException("Original gene analysis requires distinct gene names and member IDs; format preservation does not admit duplicates");
            if (Math.multiplyExact((long)structural.model().ids().size(),group.variants().size()) > spec.maxGroupCells())
                throw new IOException("Whole gene exceeds max_group_genotype_cells; no prefix or participant subset admitted");
        }
        long auditCells = Math.multiplyExact(Math.multiplyExact(groups.variantOccurrences(),structural.model().ids().size()),
                Math.multiplyExact((long)spec.masks().annotations().size(),spec.masks().maximumMafs().size()));
        if (auditCells > spec.maxAuditCells()) throw new IOException("Whole native gene audit exceeds max_audit_genotype_cells; no masks or variants dropped");
        NextflowFiles.writeJson(work.resolve("original-group-format.json"),groups.report());
        writeVariantLedger(spec,structural,work);
        var prepared = new Prepared(spec,structural,target,groups,Map.of(spec.groupFile(),hash,target,hash));
        prepared.verify(); return prepared;
    }

    static void writeVariantLedger(Spec spec,SaigeSingleInputs.Prepared structural,Path work) throws IOException {
        try(var writer = Files.newBufferedWriter(work.resolve("gene-variant-ledger.tsv"),StandardCharsets.UTF_8)) {
            writer.write("MarkerID\tCHR\tPOS\tstatus\tpost_imputation_AF\tpost_imputation_MAC\tmissing_rate\n");
            for (var d : structural.decisions()) {
                var s = d.calls();
                String status = s == null ? d.status() : SaigeGenotypes.passesGroupQc(s,spec.masks().minimumMaf(),
                        spec.masks().minimumMac(),spec.masks().maximumMissing()) ? "eligible-before-group-masks" : "excluded-original-gene-post-imputation-QC";
                writer.write(d.id()+"\t"+d.chromosome()+"\t"+d.position()+"\t"+status+"\t"
                        +(s==null?"\t\t":s.frequency()+"\t"+Math.min(s.alleleCount(),2.0*s.samples()-s.alleleCount())+"\t"+s.missingRate())+"\n");
            }
        }
    }

    static List<String> command(Prepared inputs,Path work) throws Exception {
        var command = new ArrayList<>(SaigeSingleInputs.command(inputs.structural(),work));
        command.removeIf(s -> s.startsWith("--idstoIncludeFile=") || s.startsWith("--SAIGEOutputFile="));
        var spec = inputs.spec(); var masks = spec.masks();
        command.removeIf(s -> s.startsWith("--minMAF=") || s.startsWith("--minMAC=") || s.startsWith("--maxMissing="));
        command.addAll(List.of("--SAIGEOutputFile="+work.resolve("original-gene-results.tsv"),"--groupFile="+inputs.groupFile(),
                "--minMAF="+masks.minimumMaf(),"--minMAC="+masks.minimumMac(),"--maxMissing="+masks.maximumMissing(),
                "--annotation_in_groupTest="+String.join(",",masks.annotations()),
                "--maxMAF_in_groupTest="+String.join(",",masks.maximumMafs().stream().map(String::valueOf).toList()),
                "--maxMAC_in_groupTest=0","--MACCutoff_to_CollapseUltraRare="+masks.collapseMac(),
                "--weights.beta=1,25","--r.corr="+(spec.burden()?"1":"0"),
                "--is_no_weight_in_groupTest="+(masks.weights()==SaigeGeneMasks.Weights.EQUAL?"TRUE":"FALSE"),
                "--minGroupMAC_in_BurdenTest="+masks.minimumBurdenMac(),"--is_output_markerList_in_groupTest=TRUE",
                "--is_single_in_groupTest=TRUE","--groups_per_chunk="+spec.groupsPerChunk(),
                "--markers_per_chunk_in_groupTest="+spec.covarianceChunk()));
        return List.copyOf(command);
    }

    private static Path resolve(Path recipe,String value) throws IOException {
        if (value.chars().anyMatch(Character::isISOControl)) throw new IOException("Gene path contains control characters");
        Path p = Path.of(value); return (p.isAbsolute()?p:recipe.getParent().resolve(p)).toAbsolutePath().normalize();
    }
}
