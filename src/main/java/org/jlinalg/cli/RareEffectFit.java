/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.rareeffect.RareEffectModel;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Fits one gene from prepared internal-minor dosages and a matched step-one null. */
final class RareEffectFit {
    private RareEffectFit() {}
    static final String HELP = """
            rareeffect fit --genotypes GENOTYPES.tsv --variants VARIANTS.tsv --null NULL.tsv
                --trait quantitative|binary --out NEW [--gene NAME] [--chrom CHR] [--adaptive-ridge true|false] [--max-memory-mib MIB]
                Genotypes: sample_id and prepared minor-dosage columns. Variants: variant, annotation;
                optional flipped, POS, Allele1 (REF), Allele2 (reported ALT). Null: sample_id, residual
                (quantitative) or sample_id, phenotype (0/1), mu (fitted probability), optional offset (binary).
                Writes effects.tsv, heritability.tsv, components.tsv, manifest.yaml and WARNINGS.txt.
            """;
    private record Table(List<String> header, LinkedHashMap<String,String[]> rows) {
        int column(String name) throws IOException {
            int idx = header.indexOf(name);
            if (idx < 0) throw new IOException("Missing column " + name + ".");
            return idx;
        }
        String optional(String[] row, String name, String fallback) {
            int idx = header.indexOf(name);
            return idx < 0 ? fallback : row[idx];
        }
    }
    private record NullRow(double residual, double phenotype, double mu, double offset) {}
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String msg) {super(msg);}
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("genotypes","variants","null","trait","out","gene","chrom","adaptive-ridge","max-memory-mib"));
            int[] code = {0};
            FollowupSupport.transaction(options,"rareeffect-fit",(dir,manifest)->{
                var warnings = new ArrayList<String>();
                var published = new ArrayList<Path>();
                Path stage = Files.createDirectory(dir.resolve("work"));
                try {
                    fit(options,stage,manifest,warnings);
                    try (var files = Files.list(stage)) {
                        for (Path f : files.toList()) published.add(Files.move(f,dir.resolve(f.getFileName())));
                    }
                } catch (NoSuchFileException | Unavailable unavailable) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + unavailable.getMessage() + " Supply a readable matching genotype, annotation and null model, then use a new --out.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + " Check identifiers, annotations, allele dosages and null-model values; retry in a new --out.");
                } finally {
                    if (code[0] != 0) for (Path path : published) Files.deleteIfExists(path);
                    FollowupSupport.removeTree(stage);
                }
                manifest.put("analysis_status",code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                manifest.put("warnings",warnings);
                Files.write(dir.resolve("WARNINGS.txt"),warnings);
                for (String warning : warnings) err.println("WARNING: " + warning);
            });
            if (code[0] == 0) out.println("RareEffect gene fit complete.");
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " Supply the required options and a new --out.");
            return 2;
        }
    }

    /** Conservative admission estimate for retained text and the simultaneous dense model matrices. */
    private static final class MemoryBudget {
        final long limit;
        long retained;
        MemoryBudget(Map<String,String> options) {
            Runtime vm=Runtime.getRuntime();
            long available=vm.maxMemory()-(vm.totalMemory()-vm.freeMemory());
            long requested=(long)FollowupSupport.integer(options,"max-memory-mib",Integer.MAX_VALUE,1,Integer.MAX_VALUE)*1024*1024;
            limit=Math.min(requested,available*2/3);
        }
        void require(double bytes) throws IOException {
            if (bytes > limit-retained)
                throw new IOException("Native fit exceeds its estimated memory allowance of "+(limit/(1024*1024))+
                        " MiB. Fit one prepared gene at a time, increase the Java heap if available, or use rareeffect original with the sparse upstream runtime.");
        }
        void row(String text, int fields) throws IOException {
            // Account for map and array entries, strings, their backing storage, and parser temporaries.
            long bytes=192L+80L*fields+4L*text.length();
            require(bytes);
            retained+=bytes;
        }
    }
    /** Bound a decompressed row before constructing a large string or its array of fields. */
    private static final class Lines {
        final Reader reader;
        final MemoryBudget budget;
        final char[] buffer=new char[8192];
        int index, count;
        Lines(Reader reader,MemoryBudget budget) {this.reader=reader;this.budget=budget;}
        String next() throws IOException {
            var line=new StringBuilder();
            for (;;) {
                if (index==count) {
                    count=reader.read(buffer);index=0;
                    if (count<0) {count=0;return line.isEmpty()?null:line.toString();}
                }
                int start=index;
                while (index<count && buffer[index]!='\n') index++;
                budget.require(8.0*(line.length()+index-start)+256);
                line.append(buffer,start,index-start);
                if (index<count) {
                    index++;
                    if (!line.isEmpty() && line.charAt(line.length()-1)=='\r') line.setLength(line.length()-1);
                    return line.toString();
                }
            }
        }
    }

    private static Table read(Map<String,String> options, String key, String id, Map<String,Object> manifest, MemoryBudget budget) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key));
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("Missing --" + key + " " + path + ".");
        manifest.put(key+"_sha256",FollowupSupport.hash(path));
        try (var reader = FollowupSupport.textReader(path)) {
            var lines = new Lines(reader,budget);
            String line = lines.next();
            if (line == null) throw new IOException("Empty --" + key + ".");
            budget.row(line,1+(int)line.chars().filter(c -> c=='\t').count());
            List<String> names = List.of(line.split("\t",-1));
            if (names.contains("") || new HashSet<>(names).size() != names.size() || !names.contains(id))
                throw new IOException("Expected distinct named columns including " + id + " in --" + key + ".");
            int idx = names.indexOf(id);
            var rows = new LinkedHashMap<String,String[]>();
            while ((line=lines.next()) != null) {
                budget.row(line,1+(int)line.chars().filter(c -> c=='\t').count());
                String[] fields = line.split("\t",-1);
                if (fields.length != names.size() || fields[idx].isBlank() || rows.putIfAbsent(fields[idx],fields)!=null)
                    throw new IOException("Malformed or duplicate " + id + " in --" + key + " near row " + (rows.size()+2) + ".");
            }
            return new Table(names,rows);
        }
    }
    private static double number(String value, String field) throws IOException {
        try {
            double n = Double.parseDouble(value);
            if (Double.isFinite(n)) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite number for " + field + ", found " + value + ".");
    }
    private static boolean flipped(String text) throws IOException {
        return switch(text.toLowerCase(Locale.ROOT)) {
            case "true","1" -> true;
            case "false","0" -> false;
            default -> throw new IOException("Invalid flipped flag " + text + ". Choose true, false, 1, or 0.");
        };
    }
    private static NullRow nullRow(Table nulls,String[] row,boolean binary) throws IOException {
        if (!binary) return new NullRow(number(row[nulls.column("residual")],"residual"),0,0,0);
        double y = number(row[nulls.column("phenotype")],"phenotype"), mu = number(row[nulls.column("mu")],"mu");
        if ((y!=0 && y!=1) || !(mu>0 && mu<1))
            throw new IOException("Binary phenotype must be 0 or 1 and fitted mu strictly between 0 and 1.");
        int offset = nulls.header.indexOf("offset");
        return new NullRow((y-mu)/Math.sqrt(mu*(1-mu)),y,mu,
                offset < 0 ? Math.log(mu/(1-mu)) : number(row[offset],"offset"));
    }
    private static void fit(Map<String,String> opts, Path stage, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String trait = FollowupSupport.required(opts,"trait");
        if (!Set.of("quantitative","binary").contains(trait)) throw new IOException("Choose quantitative or binary --trait.");
        boolean binary = trait.equals("binary"), adaptive = FollowupSupport.bool(opts,"adaptive-ridge",false);
        var budget = new MemoryBudget(opts);
        Table genotypes = read(opts,"genotypes","sample_id",manifest,budget);
        Table variants = read(opts,"variants","variant",manifest,budget);
        Table nulls = read(opts,"null","sample_id",manifest,budget);
        var names = genotypes.header.stream().filter(name -> !name.equals("sample_id")).toList();
        if (names.isEmpty() && variants.rows.isEmpty()) throw new Unavailable("The prepared gene has no retained variants.");
        if (names.isEmpty() || !variants.rows.keySet().equals(new HashSet<>(names)))
            throw new IOException("Genotype columns and variant keys must match exactly.");
        int p = names.size();
        int[] annotation = new int[p], genoCol = new int[p];
        boolean[] flip = new boolean[p];
        for (int j=0;j<p;j++) {
            var row = variants.rows.get(names.get(j));
            annotation[j] = RareEffectModel.GROUPS.indexOf(row[variants.column("annotation")]);
            if (annotation[j] < 0) throw new IOException("Use annotation lof, missense, or synonymous for " + names.get(j) + ".");
            flip[j] = flipped(variants.optional(row,"flipped","false"));
            genoCol[j] = genotypes.column(names.get(j));
        }
        var ids = nulls.rows.keySet().stream().filter(genotypes.rows::containsKey).toList();
        int n = ids.size();
        if (n < 2) throw new Unavailable("Fewer than two samples occur in both genotype and null tables.");
        if (n != genotypes.rows.size() || n != nulls.rows.size())
            warnings.add("Fitted " + n + " intersecting sample IDs from " + genotypes.rows.size() + " genotype and " + nulls.rows.size() + " null rows. Residual variance uses the full null.");
        if (binary && !nulls.header.contains("offset"))
            warnings.add("Derived offsets from logit(mu). Supply step-one linear.predictors minus its intercept to reproduce archived binary Firth fits.");
        // G, weighted design, group copies, SVD vectors and temporary matrices, Gram and joint inverses.
        double modelBytes = 96.0*n*p + 192.0*p*p + 1024.0*n + 512.0*p + 256.0*nulls.rows.size();
        budget.require(modelBytes);
        manifest.put("memory_allowance_bytes",budget.limit);
        manifest.put("estimated_peak_bytes",(long)(budget.retained+modelBytes));
        var data = new LinkedHashMap<String,NullRow>();
        double mean = 0, sumSquares = 0;
        for (var entry : nulls.rows.entrySet()) {
            var observation = nullRow(nulls,entry.getValue(),binary);
            data.put(entry.getKey(),observation);
            double diff = observation.residual-mean;
            mean += diff/data.size();
            sumSquares += diff*(observation.residual-mean);
        }
        double sigmaSq = sumSquares/(data.size()-1);
        double[][] g = new double[n][p];
        double[] residual = new double[n], y = binary ? new double[n] : null, mu = binary ? new double[n] : null, offset = binary ? new double[n] : null;
        for (int i=0;i<n;i++) {
            var observation = data.get(ids.get(i));
            residual[i] = observation.residual;
            if (binary) {y[i]=observation.phenotype;mu[i]=observation.mu;offset[i]=observation.offset;}
            var row = genotypes.rows.get(ids.get(i));
            for (int j=0;j<p;j++) g[i][j] = number(row[genoCol[j]],names.get(j));
        }
        var result = RareEffectModel.fit(g,annotation,residual,sigmaSq,y,mu,offset,adaptive);
        String gene = opts.getOrDefault("gene","gene"), chrom = opts.getOrDefault("chrom","NA");
        if (gene.isBlank() || chrom.isBlank() || (gene+chrom).matches("(?s).*[\\t\\r\\n].*"))
            throw new IOException("Use nonempty, single-line gene and chromosome labels.");
        try (var w = Files.newBufferedWriter(stage.resolve("effects.tsv"))) {
            row(w,"gene","CHR","POS","MarkerID","Allele1","Allele2","annotation","is_UR","AC_Allele2","AF_Allele2","BETA","SE","PEV","pre_Firth_beta","firth_applied","flipped");
            for (int j=0;j<p;j++) {
                String marker = names.get(j);var v = variants.rows.get(marker);
                boolean ur = marker.endsWith("_UR");
                double ac = flip[j] ? 2.0*n-result.mac()[j] : result.mac()[j];
                double sign = flip[j] ? -1 : 1;
                row(w,gene,chrom,variants.optional(v,"POS","NA"),marker,variants.optional(v,"Allele1","NA"),
                        variants.optional(v,"Allele2","NA"),RareEffectModel.GROUPS.get(annotation[j]),ur?"TRUE":"FALSE",
                        ur?"NA":ac,ur?"NA":ac/(2*n),sign*result.effect()[j],Math.sqrt(result.pev()[j]),result.pev()[j],
                        sign*result.preCorrection()[j],result.firth()[j],flip[j]);
            }
        }
        try (var h = Files.newBufferedWriter(stage.resolve("heritability.tsv"));
             var c = Files.newBufferedWriter(stage.resolve("components.tsv"))) {
            row(h,"gene","CHR","group","h2","h2_signed","tau_adj","n_variants");
            row(c,"group","n_variants","working_trace","delta","tau_marginal_mom","tau_joint_mom","tau_ml","tau_adj");
            double sum = 0;
            for (int a=0;a<3;a++) {
                String group = RareEffectModel.GROUPS.get(a);
                var component = result.components()[a];
                row(h,gene,chrom,group,component.h2(),result.sign()*component.h2(),component.adjusted(),component.columns());
                row(c,group,component.columns(),component.trace(),component.delta(),component.moment(),component.jointMoment(),component.tau(),component.adjusted());
                sum += component.h2();
            }
            row(h,gene,chrom,"all",Math.abs(result.sign()*sum),result.sign()*sum,"NA",p);
        }
        if (!result.joint()) warnings.add("At least one annotation group is absent. Group variances follow the archived marginal estimator.");
        if (result.firthFallbacks()>0) warnings.add(result.firthFallbacks()+" penalized Firth passes reached 50 iterations. The archived procedure uses their unpenalized estimates.");
        manifest.put("samples",n);manifest.put("null_samples",data.size());manifest.put("variants",p);
        manifest.put("gene",gene);manifest.put("chromosome",chrom);manifest.put("trait",trait);
        manifest.put("sigma_squared",sigmaSq);manifest.put("joint_variance_fit",result.joint());
        manifest.put("adaptive_ridge",adaptive);manifest.put("ridge_iterations",result.ridgeIterations());
        manifest.put("firth_fallback_passes",result.firthFallbacks());
    }
    private static void row(BufferedWriter writer, Object... fields) throws IOException {
        for (int i=0;i<fields.length;i++) {
            if (i>0) writer.write('\t');
            Object value=fields[i];
            writer.write(value instanceof Double n && Double.isNaN(n) ? "NA" : value.toString());
        }
        writer.newLine();
    }
}
