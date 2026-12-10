/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import org.jlinalg.genetics.PlinkBedDataset;

/** Executes the original, unmodified FAst Marginal Epistasis binary. */
final class FameOriginalCli {
    private static final Map<String,String> PINS = Map.of(
            "cfdd03f","cfdd03f241400ff9dc045370540204013d65fb99",
            "1.0.0","ff9398e6f9d339479ceeeb73e9935f36d2c0fb45");
    private static final String SETUP = "Build the matching GENIE_GxG with tools/literature/fame/runtime_install.py, "
            + "then pass --binary /absolute/path/GENIE_GxG. See docs/literature/fame/ORIGINAL.md.";
    static final String HELP = """
            fame fit-original --bfile PREFIX --phenotypes FILE --variant BIM_ID --annotation FILE --out NEW
              [--trait COLUMN] [--sample-key fid-iid|fid] [--gxg-bin 0] [--random-vectors 100]
              [--jackknife-blocks 10] [--covariates FILE] [--fixed-focal true|false]
              [--version cfdd03f|1.0.0] [--binary PATH] [--timeout-seconds 86400]
            Input is SNP-major PLINK with one 0/1 annotation column per bin and one assigned bin per BIM row.
            Trait and covariate headers start FID IID. --sample-key fid permits unique family-ID matching.
            --gxg-bin is zero-based. --variant selects one focal marker in the full background.
            The P242 FAME commit cfdd03f seeds its random probes from wall-clock seconds. The source
            reports component estimates and analytic SEs in original.results.txt and components.tsv.
            See original.log, analysis-status.json and WARNINGS.md for failures or skipped installation.
            """;

    private FameOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("bfile","phenotypes","variant","annotation","trait",
                    "sample-key","gxg-bin","random-vectors","jackknife-blocks","covariates","fixed-focal","version",
                    "binary","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("fame","fit-original",opts,out,err,
                    (work,manifest,warnings)->fit(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See fame fit-original --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String edition = opts.getOrDefault("version","cfdd03f");
        if (!PINS.containsKey(edition)) throw new IOException("Choose --version cfdd03f or 1.0.0");
        Path prefix = Path.of(FollowupSupport.required(opts,"bfile")).toAbsolutePath().normalize();
        Path pheno = input(FollowupSupport.required(opts,"phenotypes"));
        Path annot = input(FollowupSupport.required(opts,"annotation"));
        Path cov = opts.containsKey("covariates") ? input(opts.get("covariates")) : null;
        String variant = FollowupSupport.required(opts,"variant");
        String key = opts.getOrDefault("sample-key","fid-iid");
        if (!Set.of("fid","fid-iid").contains(key)) throw new IOException("Choose --sample-key fid-iid or fid");
        String fixed = opts.getOrDefault("fixed-focal","false");
        if (!Set.of("true","false").contains(fixed)) throw new IOException("Choose --fixed-focal true or false");
        if (fixed.equals("true") && cov == null) throw new IOException("--fixed-focal true requires a covariate file");
        int k = FollowupSupport.integer(opts,"random-vectors",100,1,Integer.MAX_VALUE);
        int blocks = FollowupSupport.integer(opts,"jackknife-blocks",10,2,Integer.MAX_VALUE);
        int gxg = FollowupSupport.integer(opts,"gxg-bin",0,0,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
        var sources = new LinkedHashMap<String,Path>();
        for (String ext : List.of("bed","bim","fam")) sources.put(ext,input(prefix+"."+ext));
        sources.put("phenotypes",pheno);
        sources.put("annotation",annot);
        if (cov != null) sources.put("covariates",cov);
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : sources.entrySet()) hashes.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        manifest.put("input_sha256",hashes);
        manifest.put("original_release",edition);
        manifest.put("requested_source_commit",PINS.get(edition));
        manifest.put("random_vectors",k);
        manifest.put("jackknife_blocks",blocks);
        manifest.put("gxg_bin",gxg);
        manifest.put("sample_key",key);
        manifest.put("fixed_focal",Boolean.parseBoolean(fixed));
        Path stage = Files.createTempDirectory(work,".original-");
        try (var data = PlinkBedDataset.open(prefix,Set.of(variant))) {
            int n = data.samples().size();
            if (n < 27) throw new IOException("GENIE_GxG requires at least 27 FAM samples for its Mailman segment width");
            if (blocks > data.variantCount()) throw new IOException("Choose --jackknife-blocks between 2 and the BIM row count");
            var locus = data.selectedVariants().get(0);
            var y = SmeInputs.readSamples(pheno,data.samples(),key,false,opts.get("trait"));
            double[] values = y.rows()[0];
            var observed = Arrays.stream(values).filter(Double::isFinite).summaryStatistics();
            if (observed.getCount()<3 || observed.getMin()==observed.getMax())
                throw new IOException("Supply at least three observed phenotypes with a variable selected trait; NA and -9 denote missing");
            writeSamples(stage.resolve("phenotypes.txt"),data.samples(),y.valueNames(),y.rows());
            if (y.matchedAliasCount()>0) warnings.add("Matched " + y.matchedAliasCount() + " unique numeric FID aliases for the phenotype.");
            if (cov != null) writeCovariates(cov,stage.resolve("covariates.txt"),data.samples(),key,manifest);
            var annotation = FameInputs.annotation(annot,Math.toIntExact(data.variantCount()));
            if (gxg >= annotation.width()) throw new IOException("--gxg-bin exceeds the zero-based annotation width");
            int partners = 0;
            try (var writer = Files.newBufferedWriter(stage.resolve("annotations.txt"))) {
                for (int j=0;j<annotation.bins().length;j++) {
                    int bin = annotation.bins()[j];
                    if (bin==gxg && j!=locus.ordinal()) partners++;
                    for (int col=0;col<annotation.width();col++) {
                        if (col!=0) writer.write(' ');
                        writer.write(col==bin ? '1' : '0');
                    }
                    writer.write('\n');
                }
            }
            if (partners==0) throw new IOException("Selected GxG bin contains no partner SNP after removing the focal variant");
            manifest.put("samples",n);
            manifest.put("observed_phenotypes",observed.getCount());
            manifest.put("trait",y.valueNames()[0]);
            manifest.put("bim_rows",data.variantCount());
            manifest.put("focal_bim_row_one_based",locus.ordinal()+1);
            manifest.put("gxg_partners",partners);
            String supplied = opts.getOrDefault("binary",System.getenv("FAME_BINARY"));
            if (supplied==null || supplied.isBlank()) throw new VariantScoreAnalysis.Unavailable("FAME executable unconfigured. "+SETUP);
            Path binary = Path.of(supplied).toAbsolutePath().normalize();
            if (!Files.isRegularFile(binary) || !Files.isExecutable(binary))
                throw new VariantScoreAnalysis.Unavailable("Requested FAME binary missing or not executable. "+SETUP);
            verifyBinary(binary,edition,manifest,warnings);
            var command = new ArrayList<>(List.of(binary.toString(),"-g",prefix.toString(),"-p","phenotypes.txt",
                    "-gxgbin",Integer.toString(gxg),"-snp",Long.toString(locus.ordinal()+1),"-k",Integer.toString(k),
                    "-jn",Integer.toString(blocks),"-annot","annotations.txt"));
            if (cov!=null) command.addAll(List.of("-c","covariates.txt"));
            if (fixed.equals("true")) command.add("-fixed");
            command.addAll(List.of("-o","variance.txt"));
            warnings.add("Original FAME draws random probes from wall-clock seconds. Independent reruns can give different estimates and SEs.");
            Path log = work.getParent().resolve("original.log");
            Process process;
            try { process = new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not launch GENIE_GxG: "+ex.getMessage()+". "+SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("FAME timed out. Inspect original.log and increase --timeout-seconds");
            } finally {
                if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
            }
            if (process.exitValue()!=0) throw new IOException("GENIE_GxG exited "+process.exitValue()+". Inspect original.log and check the input model and memory");
            Path result = stage.resolve("variance.txt");
            if (!Files.isRegularFile(result)) throw new IOException("FAME returned without a variance-component table. Inspect original.log");
            Files.copy(result,work.getParent().resolve("original.results.txt"));
            parse(result,work,locus,annotation.width());
            for (var entry : sources.entrySet()) if (!hashes.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue())))
                throw new IOException("Input changed while FAME was running: "+entry.getKey()+". Retry with a stable file");
        } finally { FollowupSupport.removeTree(stage); }
    }

    static void verifyBinary(Path binary,String edition,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String digest = FollowupSupport.hash(binary);
        manifest.put("executable_sha256",digest);
        Path receipt = Path.of(binary+".source.tsv");
        if (Files.notExists(receipt)) {
            manifest.put("source_verification","user-supplied executable; source unverified");
            warnings.add("SOURCE UNVERIFIED. The supplied FAME binary has no installation receipt. Confirm its source before attributing a result to the requested edition. Its observed SHA-256 is "+digest+". "+SETUP);
            return;
        }
        if (!Files.isRegularFile(receipt) || Files.size(receipt)>512 ||
                !Files.readString(receipt).strip().equals(PINS.get(edition)+"\t"+digest))
            throw new VariantScoreAnalysis.Unavailable("Existing FAME source receipt conflicts with the requested release or executable digest. "+SETUP);
        manifest.put("source_verification","installer receipt and executable SHA-256 verified");
        manifest.put("source_commit",PINS.get(edition));
    }

    private static Path input(String value) throws IOException {
        Path path = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Input is unavailable: "+value);
        return path;
    }

    private static void writeCovariates(Path source, Path output, List<PlinkBedDataset.Sample> samples,
            String key, Map<String,Object> manifest) throws IOException {
        String[] columns;
        try (var reader = Files.newBufferedReader(source)) {
            String first = reader.readLine();
            if (first==null) throw new IOException("Empty covariate file");
            var header = first.strip().split("\\s+");
            if (header.length < 3) throw new IOException("Expected FID IID followed by covariate columns");
            columns=Arrays.copyOfRange(header,2,header.length);
        }
        double[][] values = new double[columns.length][];
        for (int j=0;j<columns.length;j++) {
            values[j]=SmeInputs.readSamples(source,samples,key,false,columns[j]).rows()[0];
            if (Arrays.stream(values[j]).noneMatch(Double::isFinite)) throw new IOException("Covariate has no observed values: "+columns[j]);
        }
        writeSamples(output,samples,columns,values);
        manifest.put("covariates",List.of(columns));
    }

    private static void writeSamples(Path path,List<PlinkBedDataset.Sample> samples,String[] labels,double[][] values) throws IOException {
        try (var writer=Files.newBufferedWriter(path)) {
            writer.write("FID IID "+String.join(" ",labels)+"\n");
            for (int i=0;i<samples.size();i++) {
                writer.write(samples.get(i).familyId()+" "+samples.get(i).individualId());
                for (double[] col:values) writer.write(" "+(Double.isNaN(col[i])?"NA":Double.toString(col[i])));
                writer.write('\n');
            }
        }
    }

    static void parse(Path result,Path output,PlinkBedDataset.Variant locus,int bins) throws IOException {
        try (var reader=Files.newBufferedReader(result);
             var tab=VariantScoreAnalysis.output(output,"components.tsv","id","index","chromosome","position","component","vc","se")) {
            for (int j=0;j<bins+2;j++) {
                String line=reader.readLine();
                var fields=line==null ? new String[0] : line.strip().split("\\s+");
                if (fields.length!=4 || !fields[0].equals("sigma^2_"+j+":") || !fields[2].equals("se:"))
                    throw new IOException("Incomplete or malformed component "+j+". Inspect original.results.txt and original.log");
                double estimate, se;
                try { estimate=Double.parseDouble(fields[1]); se=Double.parseDouble(fields[3]); }
                catch (NumberFormatException ex) { throw new IOException("Invalid or nonfinite FAME component "+j+". Inspect original.results.txt and check genotype variation, covariate rank and GxG bin support"); }
                if (!Double.isFinite(estimate)||!Double.isFinite(se)||se<0) throw new IOException("Nonfinite estimate or invalid SE at component "+j+". Inspect original.results.txt, covariates and annotation support");
                String label=j<bins ? "additive_"+j : j==bins ? "gxg" : "error";
                tab.printRecord(locus.id(),locus.ordinal()+1,locus.chromosome(),locus.position(),label,fields[1],fields[3]);
            }
            if (reader.readLine()!=null) throw new IOException("Unexpected extra FAME component rows. Verify the selected release and annotation");
        }
    }
}
