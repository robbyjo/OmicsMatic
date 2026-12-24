/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.GenesisPcair;
import org.jlinalg.genetics.GenesisPcairPartition;
import org.jlinalg.genetics.SnprelateVariantQc;
import static org.jlinalg.cli.FollowupSupport.*;

/** Native exact PC-AiR with transactional output and independent sample/marker ledgers. */
final class PcairNative {
    private PcairNative() {}
    static final String HELP = """
        genesis-tools pcair --bfile PREFIX --source king|matrix|kin-file --components K --out NEW
          [--kinship-threshold 0.02209708691207961] [--divergence-threshold -0.02209708691207961]
          [--maf 0] [--missing-rate 0.01] [--maximum-products 1000000000]
        Native Java exact autosomal BED fit with GENESIS partitioning and SNPRelate projections.
        king computes KING-robust with no family grouping on the supplied panel.
        matrix requires --matrix-samples TSV --kinship TSV [--divergence TSV].
        kin-file requires --kin-file FILE with complete KING Kinship pairs and unique IIDs.
        Review sample roles, projection coverage and retained variants before using scores.
        See docs/literature/pcair-native.md. Keep participant tables private.
        """;
    private static final Set<String> KEYS = Set.of("bfile","source","components","out","maf","missing-rate",
            "kinship-threshold","divergence-threshold","matrix-samples","kinship","divergence","kin-file",
            "maximum-products");

    static int run(String[] args, PrintStream out, PrintStream err) {
        args = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log")).toArray(String[]::new);
        if (args.length==1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args,KEYS);
            return VariantScoreAnalysis.execute("genesis-tools","pcair",o,out,err,
                    (d,manifest,warnings) -> fit(o,d,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See genesis-tools pcair --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> o, Path dir, Map<String,Object> log, List<String> warnings)
            throws Exception {
        String source = required(o,"source");
        boolean supplied = source.equals("matrix"), file = source.equals("kin-file");
        if (!supplied && !file && !source.equals("king"))
            throw new IOException("Choose --source king, matrix or kin-file");
        for (String key:List.of("kinship","matrix-samples","divergence","kin-file"))
            if (o.containsKey(key) && !(key.equals("kin-file") ? file : supplied))
                throw new IOException("--"+key+" conflicts with --source "+source);
        double cut = Math.pow(2,-5.5);
        int k = integer(o,"components",0,1,100);
        var settings = new GenesisPcair.Settings(k,number(o,"kinship-threshold",cut),
                number(o,"divergence-threshold",-cut),number(o,"maf",0),number(o,"missing-rate",.01),
                Long.parseLong(o.getOrDefault("maximum-products","1000000000")));
        Path prefix = Path.of(required(o,"bfile"));
        var inputs = PcairInput.load(prefix);
        var files = new TreeMap<String,Path>();
        var hashes = new TreeMap<>(inputs.hashes());
        for (String s:List.of("bed","bim","fam")) files.put(s,Path.of(prefix+"."+s));
        if (supplied || file) {
            var keys = file ? List.of("kin-file") : o.containsKey("divergence")
                    ? List.of("matrix-samples","kinship","divergence") : List.of("matrix-samples","kinship");
            for (String s:keys) {
                Path p = Path.of(required(o,s));
                if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
                if (!Files.isRegularFile(p) || Files.size(p) > (128L<<20))
                    throw new IOException("Use a regular --"+s+" file within 128 MiB");
                files.put(s,p);
                hashes.put(s,hash(p));
            }
        }
        log.put("engine","native-java");
        log.put("input_sha256",hashes);
        log.put("source",source);
        log.put("components",k);
        log.put("maf",settings.maf());
        log.put("missing_rate",settings.missingRate());
        log.put("kinship_threshold",settings.kinship());
        log.put("divergence_threshold",settings.divergence());
        log.put("maximum_products",settings.maxProducts());
        var samples = inputs.samples();
        double[][] kin=null, div=null;
        int[] order=null;
        if (supplied) {
            Path roster=files.get("matrix-samples");
            kin=PcairInput.matrix(roster,files.get("kinship"),samples);
            order=PcairInput.matrixOrder(roster,samples);
            if (files.containsKey("divergence"))
                div=PcairInput.matrix(roster,files.get("divergence"),samples);
        } else if (file) {
            var report=PcairKingFile.load(files.get("kin-file"),samples);
            kin=report.values();
            order=report.order();
            warnings.add("KING pair matching uses IID alone. Confirm the identifiers and matrix order against the original analysis.");
        } else {
            warnings.add("KING-robust used all samples without family grouping on this BED panel. "
                    + "Supply the original matrix if the study used a separate panel or other settings.");
        }
        if (div==null) warnings.add("Kinship also determines ancestry divergence. Verify that this matches the study.");
        GenesisPcair.Result result;
        try {
            result=GenesisPcair.fit(inputs.markers(),samples,inputs.dosages(),kin,div,order,settings);
        } catch (GenesisPcairPartition.SourceFailure e) {
            warnings.addAll(e.warnings());
            throw new IOException(e.sourceCode()+". "+e.getMessage(),e);
        }
        for (var input:files.entrySet())
            if (!hash(input.getValue()).equals(hashes.get(input.getKey())))
                throw new IOException("Input changed during PC-AiR. Check "+input.getKey());
        var part=result.partition();
        warnings.addAll(part.warnings());
        log.put("unrelated",part.unrelated().size());
        log.put("related",part.related().size());
        log.put("partition_iterations",part.iterations());
        log.put("scaled_trace",result.trace());
        log.put("maximum_scaled_absolute_eigen_residual",result.maximumResidual());
        int retained=0;
        try (var tab=VariantScoreAnalysis.output(dir,"variant-qc.tsv","index","variant","A1","A2",
                "king_qc","unrelated_called","unrelated_frequency","unrelated_missing_rate","pca_qc")) {
            for (int j=0;j<inputs.markers().size();j++) {
                var m=inputs.markers().get(j);
                var qc=result.variants().get(j);
                var u=qc.unrelated();
                if (SnprelateVariantQc.selected(qc.pcaDecision())) retained++;
                tab.printRecord(j+1,m.id(),m.countedAllele(),m.otherAllele(),
                        qc.kingDecision().map(Enum::name).orElse("SUPPLIED"),u.counts().called(),
                        Double.isFinite(u.alleleFrequency()) ? u.alleleFrequency() : "NA",u.missingRate(),qc.pcaDecision());
            }
        }
        log.put("retained_markers",retained);
        if (retained!=inputs.markers().size())
            warnings.add("PCA retained "+retained+" of "+inputs.markers().size()
                    +" markers. Check the unrelated subset and rejected rows in variant-qc.tsv.");
        if (part.related().isEmpty()) warnings.add("The partition selected everyone for PCA. Check the threshold and identifiers.");
        var ranks=new int[samples.size()];
        for (int i=0;i<ranks.length;i++) ranks[order==null ? i : order[i]]=i+1;
        int partial=0, empty=0;
        var header=new ArrayList<>(List.of("index","fid","iid","matrix_row","subset","observed","coverage"));
        for (int c=1;c<=k;c++) header.add("PC"+c);
        try (var tab=VariantScoreAnalysis.output(dir,"scores.tsv",header.toArray(String[]::new))) {
            for (int i=0;i<samples.size();i++) {
                int count=result.observed(i);
                if (count==0) empty++;
                else if (count<retained) partial++;
                var row=new Object[7+k];
                row[0]=i+1;
                row[1]=samples.get(i).familyId();
                row[2]=samples.get(i).individualId();
                row[3]=ranks[i];
                row[4]=result.unrelated(i) ? "unrelated" : "related";
                row[5]=count;
                row[6]=count==0 ? "NO_OBSERVATIONS" : count==retained ? "COMPLETE" : "PARTIAL";
                for (int c=0;c<k;c++) row[7+c]=result.coordinate(i,c);
                tab.printRecord(row);
            }
        }
        if (partial>0) warnings.add(partial+" people have incomplete data. Missing calls make zero centered contributions.");
        if (empty>0) warnings.add("WARNING. "+empty+" projections have no observed retained markers. "
                +"Their zero scores carry no ancestry information. Exclude NO_OBSERVATIONS rows from interpretation.");
        try (var tab=VariantScoreAnalysis.output(dir,"eigenvalues.tsv","component","eigenvalue","proportion")) {
            for (int c=0;c<k;c++) tab.printRecord(c+1,result.eigenvalue(c),result.proportion(c));
        }
        double[][] matrix=result.kinship();
        try (var tab=VariantScoreAnalysis.output(dir,"kinship.tsv","row","column","kinship")) {
            for (int i=0;i<matrix.length;i++) for (int j=0;j<=i;j++)
                tab.printRecord(i+1,j+1,matrix[i][j]);
        }
        warnings.add("Check the fitting and projected sets in scores.tsv before using ancestry covariates. "
                + "Review LD pruning and compare subspaces for nearly tied PCs. Component signs may differ.");
    }
}
