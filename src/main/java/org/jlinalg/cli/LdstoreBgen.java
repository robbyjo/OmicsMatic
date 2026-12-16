/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.stream.IntStream;
import org.jlinalg.pipeline.BgenVariantSource;
import org.jlinalg.pipeline.VariantRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Signed reference-panel correlation calculation in the study's .z file order. */
final class LdstoreBgen {
    private LdstoreBgen() {}

    static final String HELP = """
            ldstore-tools from-bgen --bgen PANEL.bgen --z REGION.z --out NEW
              [--sample OXFORD.sample] [--n-samples COUNT] [--max-missing 0.1] [--threads 1]
            Calculate signed Pearson correlations of diploid allele dosages from a prepared panel.
            The .z file starts with rsid chromosome position allele1 allele2. Use unique loci and
            matching alleles. Columns and rows of matrix.ld follow the .z order. Check variants.tsv.
            SKIP3. Restore missing files. FAIL2. Correct unmatched axes, ploidy or genotype quality.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bgen","sample","z","n-samples","max-missing","threads","out"));
            return VariantScoreAnalysis.execute("ldstore-tools","from-bgen",opts,out,err,
                    (dir,meta,warnings) -> analyze(opts,dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See ldstore-tools from-bgen --help.");
            return 2;
        }
    }

    private record Key(String id, String chromosome, long position, String first, String second) {
        static Key of(String id,String chr,long pos,String a,String b) throws IOException {
            if (id.isBlank() || id.equals(".") || chr.isBlank() || pos<1 || a.equals(b)
                    || a.isBlank() || b.isBlank() || a.equals(".") || b.equals("."))
                throw new IOException("Expected complete distinct alleles, rsID and positive position");
            if (chr.matches("0[1-9]")) chr=chr.substring(1);
            int order=a.compareTo(b);
            return new Key(id,chr,pos,order<0?a:b,order<0?b:a);
        }
    }

    private record Axis(Key key,String chromosome,String a1,String a2,int index) {}
    private record Column(double[] unit, boolean swapped, int missing, double frequency) {}

    private static Map<Key,Axis> axes(Path path) throws IOException {
        var result=new LinkedHashMap<Key,Axis>();
        try (var in=FollowupSupport.textReader(path)) {
            String head=in.readLine();
            String[] names=head==null ? new String[0] : head.strip().split("\\s+");
            if (names.length<5 || !String.join(" ",Arrays.copyOf(names,5))
                    .equals("rsid chromosome position allele1 allele2"))
                throw new IOException("Check the five leading .z columns in --help");
            for (String line; (line=in.readLine())!=null;) {
                String[] row=line.strip().split("\\s+");
                if (row.length!=names.length) throw new IOException("Ragged .z file");
                Key key=Key.of(row[0],row[1],Long.parseLong(row[2]),row[3],row[4]);
                Axis axis=new Axis(key,row[1],row[3],row[4],result.size());
                if (result.putIfAbsent(key,axis)!=null)
                    throw new IOException("Duplicate .z variant "+key.id);
            }
        }
        if (result.isEmpty()) throw new IOException("No variants in .z file");
        return result;
    }

    private static Column normalize(VariantRecord v, Axis target, double cutoff) throws IOException {
        double[] g=v.dosages();
        byte[] ploidies=v.genotypeMetadata().observedPloidies();
        boolean swapped=v.referenceAllele().equals(target.a2);
        int missing=0;
        double sum=0, min=Double.POSITIVE_INFINITY, max=Double.NEGATIVE_INFINITY;
        for (int j=0; j<g.length; j++) {
            if (ploidies[j]!=2) throw new IOException("Use diploid samples for "+v.id());
            if (Double.isNaN(g[j])) {
                missing++;
                continue;
            }
            if (!Double.isFinite(g[j]) || g[j]<0 || g[j]>2)
                throw new IOException("Invalid diploid dosage for "+v.id());
            if (swapped) g[j]=2-g[j];
            sum+=g[j];
            min=Math.min(min,g[j]);
            max=Math.max(max,g[j]);
        }
        int observed=g.length-missing;
        if (observed<2 || (double)missing/g.length>cutoff)
            throw new IOException("Too few observations or excessive missing data for "+v.id());
        if (max-min<1e-14) throw new IOException("Remove the constant dosage for "+v.id()+" from the .z file");
        double mean=sum/observed;
        double square=0;
        for (int j=0; j<g.length; j++) {
            g[j]=Double.isNaN(g[j]) ? 0 : g[j]-mean;
            square+=g[j]*g[j];
        }
        double norm=Math.sqrt(square);
        for (int j=0; j<g.length; j++) g[j]/=norm;
        return new Column(g,swapped,missing,mean/2);
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        var panel=input(opts,"bgen");
        var z=input(opts,"z");
        var sample=opts.containsKey("sample") ? input(opts,"sample") : null;
        int threads=Integer.parseInt(opts.getOrDefault("threads","1"));
        double cutoff=Double.parseDouble(opts.getOrDefault("max-missing","0.1"));
        if (threads<1 || threads>256 || !(cutoff>=0 && cutoff<1))
            throw new IOException("Use 1–256 threads and a missing fraction in [0,1)");
        var supplied=sample==null ? null : QctoolCli.oxford(sample.path());
        var src=BgenVariantSource.byRsid(panel.path(),supplied);
        var ids=src.metadata().sampleIds();
        QctoolCli.checkIds(ids,supplied);
        int n=ids.size();
        if (n<2 || opts.containsKey("n-samples") && Integer.parseInt(required(opts,"n-samples"))!=n)
            throw new IOException("Check the prepared reference panel sample count");
        var axes=axes(z.path());
        int count=axes.size();
        if (8.0*n*count+4.0*count*(count+1.0)>0.8*Runtime.getRuntime().maxMemory())
            throw new IOException("Increase Java -Xmx for the selected panel or use a smaller region");
        var columns=new Column[count];
        int missing=0, swaps=0, other=0;
        try (var reader=src.open()) {
            for (var block=reader.read(8); block!=null; block=reader.read(8)) {
                for (var v : block.variants()) {
                    var key=Key.of(v.id(),v.chromosome(),v.position(),v.referenceAllele(),v.alternateAllele());
                    Axis axis=axes.get(key);
                    if (axis==null) {
                        other++;
                        continue;
                    }
                    if (columns[axis.index]!=null) throw new IOException("Duplicate BGEN match for "+key.id);
                    Column column=normalize(v,axis,cutoff);
                    columns[axis.index]=column;
                    missing=Math.addExact(missing,column.missing);
                    if (column.swapped) swaps++;
                }
            }
        }
        try (var table=VariantScoreAnalysis.output(dir,"variants.tsv","rsid","chromosome","position",
                "allele1","allele2","z_index","swapped","missing","allele2_frequency")) {
            for (var axis : axes.values()) {
                var c=columns[axis.index];
                if (c==null) throw new IOException("Unmatched .z row "+(axis.index+1)+" for "+axis.key.id
                        +". Check rsID, chromosome, position, alleles and build");
                table.printRecord(axis.key.id,axis.chromosome,axis.key.position,axis.a1,axis.a2,axis.index+1,
                        c.swapped,c.missing,c.frequency);
            }
        }
        if (missing!=0) warnings.add(missing+" dosages replaced by the observed variant mean. Inspect variants.tsv.");
        if (other!=0) warnings.add(other+" BGEN variants outside the .z axes. Verify the selected region.");
        if (swaps!=0) warnings.add(swaps+" dosage directions reversed to match the .z alleles. Review variants.tsv.");
        writeMatrix(dir.resolve("matrix.ld"),columns,threads);
        meta.put("variants",count);
        meta.put("samples",n);
        meta.put("max_missing",cutoff);
        meta.put("threads",threads);
        meta.put("bgen_sha256",panel.sha256());
        meta.put("z_sha256",z.sha256());
        if (sample!=null) {
            meta.put("sample_sha256",sample.sha256());
            sample.check();
        }
        panel.check();
        z.check();
    }

    private static void writeMatrix(Path file, Column[] columns, int threads) throws Exception {
        int p=columns.length;
        var triangle=new double[p][];
        var pool=new ForkJoinPool(threads);
        try {
            pool.submit(() -> IntStream.range(0,p).parallel().forEach(i -> {
                double[] row=new double[i+1], left=columns[i].unit;
                row[i]=1;
                for (int j=0; j<i; j++) {
                    double[] right=columns[j].unit;
                    double sum=0;
                    for (int s=0; s<left.length; s++) sum+=left[s]*right[s];
                    row[j]=Math.max(-1,Math.min(1,sum));
                }
                triangle[i]=row;
            })).get();
        } finally {
            pool.shutdown();
        }
        try (var out=Files.newBufferedWriter(file)) {
            for (int i=0; i<p; i++) {
                for (int j=0; j<p; j++) {
                    if (j!=0) out.write(' ');
                    out.write(Double.toString(i>=j ? triangle[i][j] : triangle[j][i]));
                }
                out.newLine();
            }
        }
    }
}
