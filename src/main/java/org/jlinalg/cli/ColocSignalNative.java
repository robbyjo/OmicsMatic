/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.coloc.ColocAbf;
import org.jlinalg.coloc.ColocAbfInput;
import org.jlinalg.coloc.ColocAbfOptions;

import static org.jlinalg.cli.ColocSignalPlan.*;
import static org.jlinalg.cli.ColocSignalsCli.*;
import static org.jlinalg.coloc.ColocAbfInput.TraitType.*;

/** Single-causal coloc ABF batches over immutable trait snapshots. */
final class ColocSignalNative {
    private ColocSignalNative() {}
    private static final Pattern SNP=Pattern.compile("[A-Za-z0-9][A-Za-z0-9._:+-]*");
    private static final Pattern NUMBER=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private static double number(String raw,int line) throws IOException {
        if (NUMBER.matcher(raw).matches()) {
            double v=Double.parseDouble(raw);
            if (Double.isFinite(v)) return v;
        }
        throw new IOException("Expected a finite number on line "+line);
    }

    private static ColocAbfInput load(Trait trait,Path snapshot) throws IOException {
        var ids=new ArrayList<String>();
        boolean beta;
        double[] x=new double[256],y=new double[256];
        try (var reader=Files.newBufferedReader(snapshot)) {
            String header=reader.readLine();
            beta="SNP\tbeta\tvarbeta".equals(header);
            if (!beta && !"SNP\tpvalues\tMAF".equals(header))
                throw new IOException("Use the exact SNP beta varbeta or SNP pvalues MAF header with tabs");
            for (String line;(line=reader.readLine())!=null;) {
                int i=ids.size();
                if (i>=ColocAbfInput.MAX_VARIANTS)
                    throw new IOException("Region exceeds the native limit of "+ColocAbfInput.MAX_VARIANTS+" variants");
                String[] fields=line.split("\t",-1);
                if (fields.length!=3 || !SNP.matcher(fields[0]).matches() ||
                        fields[0].equals("NA") || fields[0].equals("null"))
                    throw new IOException("Check SNP ID and three fields on line "+(i+2));
                if (i==x.length) {
                    x=Arrays.copyOf(x,2*i);
                    y=Arrays.copyOf(y,2*i);
                }
                x[i]=number(fields[1],i+2);
                y[i]=number(fields[2],i+2);
                if (beta) {
                    if (!(y[i]>0) || !Double.isFinite(x[i]/Math.sqrt(y[i])))
                        throw new IOException("Use positive varbeta and finite Z on line "+(i+2));
                } else if (!(x[i]>0 && x[i]<=1 && y[i]>0 && y[i]<=0.5)) {
                    throw new IOException("Use P in (0,1] and MAF in (0,0.5] on line "+(i+2));
                }
                ids.add(fields[0]);
            }
        }
        if (ids.size()<2) throw new IOException("Provide at least two distinct variants");
        x=Arrays.copyOf(x,ids.size());
        y=Arrays.copyOf(y,ids.size());
        boolean quant=trait.type().equals("quant");
        return new ColocAbfInput(quant?QUANTITATIVE:CASE_CONTROL,ids,
                beta?x:null,beta?y:null,beta?null:x,beta?null:y,(double)trait.n(),
                quant?trait.sdY():null,quant?null:trait.s(),null);
    }

    /** Bound resident inputs independently of the number of comparisons in the manifest. */
    private static final class Cache {
        private final LinkedHashMap<Trait,ColocAbfInput> parsed=new LinkedHashMap<>(16,0.75f,true);
        private final Map<Trait,String> failed=new HashMap<>();
        private final Path tmp;
        private final Map<Path,String> files;
        private int variants;
        Cache(Path tmp,Map<Path,String> files) {this.tmp=tmp;this.files=files;}

        ColocAbfInput get(Trait t) throws IOException {
            if (failed.containsKey(t)) throw new IOException(failed.get(t));
            var value=parsed.get(t);
            if (value!=null) return value;
            try {
                value=load(t,tmp.resolve(files.get(t.stats())));
            } catch (IllegalArgumentException | IOException e) {
                String detail="Check trait "+t.id()+". "+message(e);
                failed.put(t,detail);
                throw new IOException(detail,e);
            }
            variants+=value.variants().size();
            var iter=parsed.values().iterator();
            while (variants>ColocAbfInput.MAX_VARIANTS && iter.hasNext()) {
                variants-=iter.next().variants().size();
                iter.remove();
            }
            parsed.put(t,value);
            return value;
        }
    }

    static void run(Options cfg,List<Job> jobs,Set<String> skipped,Map<Path,String> files,Path tmp,Path dir)
            throws IOException {
        var cache=new Cache(tmp,files);
        var options=new ColocAbfOptions(cfg.p1(),cfg.p2(),cfg.p12(),null,null);
        Files.writeString(dir.resolve("runtime.tsv"),"engine\tjava\tmethod\tcoloc_reference\n"+
                row("native",Runtime.version(),"abf","6.0.3"));
        try (var status=Files.newBufferedWriter(tmp.resolve("status.tsv"));
             var post=Files.newBufferedWriter(tmp.resolve("post.tsv"));
             var snps=Files.newBufferedWriter(tmp.resolve("snps.tsv"));
             var warnings=Files.newBufferedWriter(tmp.resolve("warnings.txt"))) {
            status.write("comparison\tstatus\tdetail\n");
            post.write("comparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4\n");
            snps.write("comparison\tsignal1\tsignal2\tSNP\tposterior\n");
            for (Job job:jobs) {
                String key=job.comparison();
                if (skipped.contains(key)) continue;
                org.jlinalg.coloc.ColocAbfResult result;
                try {
                    var a=cache.get(job.first());
                    var b=cache.get(job.second());
                    // The single-pair routine can adjust priors. The batch contract rejects
                    // a prior mass of one or more on either full trait before intersection.
                    // p12 <= min(p1,p2), so its mass on the shared subset is also below one.
                    if (cfg.p1()*a.variants().size()>=1 || cfg.p2()*b.variants().size()>=1)
                        throw new IllegalArgumentException("Prior times SNP count must be below one. Specify smaller priors.");
                    result=ColocAbf.analyze(a,b,options);
                    if (result.variants().size()<2)
                        throw new IllegalArgumentException("Fewer than two shared SNPs. Check regional coverage and IDs.");
                } catch (IllegalArgumentException | IOException e) {
                    status.write(row(key,"FAIL2",message(e)));
                    continue;
                }
                for (String warning:result.warnings()) warnings.write("* "+key+" "+clean(warning)+"\n");
                var h=result.hypothesisPosteriors();
                post.write(row(key,0,0,result.variants().size(),h[0],h[1],h[2],h[3],h[4]));
                for (var variant:result.variants())
                    snps.write(row(key,0,0,variant.id(),variant.sourceConditionalSharedPosterior()));
                status.write(row(key,"OK","-"));
            }
        }
    }
}
