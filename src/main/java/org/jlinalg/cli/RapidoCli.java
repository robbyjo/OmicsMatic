/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native RapidoPGS-single, prior scale estimation and the R048 PLINK input convention. */
final class RapidoCli {
    private RapidoCli() {}

    private static final String HELP = """
            rapidopgs single --input FILE --trait quant|cc [--blocks FILE] [--build hg19|hg38]
              [--n N | --n-column COLUMN] [--pi P] [--sd-prior SD] [--filter X]
              [--recalc true|false] --out NEW
            rapidopgs plink --assoc FILE --freq FILE --blocks FILE [--n N] [--build hg19|hg38]
              [--pi P] [--sd-prior SD] [--filter X] [--recalc true|false] --out NEW
            rapidopgs prior --input FILE --h2 VALUE (--n N | --n-column COLUMN) [--pi P] --out NEW
            rapidopgs blocks --archive FILE --build hg19|hg38 [--rscript PATH] [--timeout SECONDS] --out NEW
              Use aligned SNPID CHR BP REF ALT BETA SE and quantitative ALT_FREQ in a TSV.
              Supply ld.block or an inclusive CHR START END block file. Default build hg19.
              Quantitative traits require sample size. PLINK OR selects case-control.
              Read WARNINGS.md and docs/literature/rapidopgs.md before scoring.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var keys=new HashSet<>(Set.of("out"));
            switch (op) {
                case "single","plink" -> {
                    keys.addAll(Set.of("blocks","build","pi","sd-prior","filter","recalc","n"));
                    keys.addAll(op.equals("plink")?Set.of("assoc","freq"):Set.of("input","trait","n-column"));
                }
                case "prior" -> keys.addAll(Set.of("input","h2","n","n-column","pi"));
                case "blocks" -> keys.addAll(Set.of("archive","build","rscript","timeout"));
                default -> throw new IllegalArgumentException("Unknown rapidopgs operation "+op);
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("rapidopgs",op,opts,out,err,(dir,m,w)->{
                switch (op) {
                    case "blocks" -> RapidoArchive.run(opts,dir,m,w);
                    case "prior" -> prior(opts,dir,m,w);
                    default -> analyze(op,opts,dir,m,w);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See rapidopgs --help.");
            return 2;
        }
    }

    private record Samples(double fixed,String column) {
        static Samples read(Map<String,String> opts,boolean required) throws IOException {
            String column=opts.get("n-column");
            if (opts.containsKey("n") && column!=null) throw new IOException("Choose --n or --n-column");
            if (opts.containsKey("n")) return new Samples(positive(opts.get("n"),"n"),null);
            if (column==null && required) throw new IOException("Supply --n or --n-column for sample size");
            return new Samples(Double.NaN,column);
        }
        double value(String text) throws IOException {
            if (column==null) return fixed;
            double n=number(text,column);
            if (n<=0) throw new IOException("Invalid sample size in "+column);
            return n;
        }
    }

    private static void prior(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w)
            throws IOException {
        double h2=number(required(opts,"h2"),"h2"), pi=number(opts.getOrDefault("pi","1e-4"),"pi");
        Samples samples=Samples.read(opts,true);
        var file=input(opts,"input");
        m.put("input_sha256",file.sha256());
        var seen=new HashSet<String>();
        var unique=new ArrayList<RapidoModel.Input>();
        int duplicates=0;
        try (var data=open(file.path(),"SNPID","SE")) {
            for (var row:data) {
                String id=field(row,"SNPID");
                if (id.equals("NA")) throw new IOException("Supply nonmissing SNPIDs");
                if (!seen.add(id)) {
                    duplicates++;
                    continue;
                }
                double n=samples.value(samples.column==null?null:field(row,samples.column));
                unique.add(new RapidoModel.Input("",0,number(field(row,"SE"),"SE"),0,n));
            }
        }
        file.check();
        if (duplicates>0) w.add("Used only the first row of each SNPID and omitted "+duplicates+" duplicate rows. Verify their order.");
        double prior=RapidoModel.prior(unique,h2,pi);
        try (var table=output(dir,"prior.tsv","h2","pi","unique_variants","duplicates","sd_prior")) {
            table.printRecord(h2,pi,unique.size(),duplicates,prior);
        }
    }

    private record Variant(int ordinal,String id,String chr,int bp,String ref,String alt,RapidoModel.Input input) {}
    private record Exclusion(int ordinal,String id,String reason) {}

    private static boolean missing(String s) { return s.equals("NA") || s.isBlank(); }
    private static String token(String value,String name) throws IOException {
        if (value.codePoints().anyMatch(Character::isWhitespace))
            throw new IOException("Remove embedded whitespace in "+name);
        return value;
    }

    private record Columns(int id,int chr,int bp,int ref,int alt,int beta,int se,int freq,int block,int n) {
        static Columns of(List<String> header,boolean quant,Samples samples,RapidoBlocks blocks) throws IOException {
            var wanted=new ArrayList<>(List.of("CHR","BP","REF","ALT","BETA","SE"));
            if (quant) wanted.add("ALT_FREQ");
            if (quant && samples.column!=null) wanted.add(samples.column);
            if (blocks==null) wanted.add("ld.block");
            if (blocks!=null && header.contains("ld.block"))
                throw new IOException("Choose either --blocks or a supplied ld.block column");
            if (!header.containsAll(wanted)) throw new IOException("Require columns "+wanted+" or use --blocks for assignment");
            return new Columns(header.indexOf("SNPID"),header.indexOf("CHR"),header.indexOf("BP"),header.indexOf("REF"),
                    header.indexOf("ALT"),header.indexOf("BETA"),header.indexOf("SE"),header.indexOf("ALT_FREQ"),
                    header.indexOf("ld.block"),samples.column==null?-1:header.indexOf(samples.column));
        }
    }

    private static final class Data {
        final List<Variant> rows=new ArrayList<>();
        final List<Exclusion> excluded=new ArrayList<>();
        final boolean quant;
        final Samples samples;
        final RapidoBlocks blocks;
        int total, missingN, invalidFreq;
        Data(boolean quant,Samples samples,RapidoBlocks blocks) {
            this.quant=quant;
            this.samples=samples;
            this.blocks=blocks;
        }

        void add(String[] a,Columns c) throws IOException {
            int i=++total;
            String chr=token(a[c.chr],"CHR");
            String id=c.id<0?chr+":"+a[c.bp]:token(a[c.id],"SNPID");
            if (missing(chr)||missing(a[c.bp])||missing(a[c.beta])||missing(a[c.se])||(quant && missing(a[c.freq]))) {
                excluded.add(new Exclusion(i,id,"missing_input"));
                return;
            }
            int bp=positive(a[c.bp],"BP");
            double se=number(a[c.se],"SE");
            if (se==0 && !quant) {
                excluded.add(new Exclusion(i,id,"cc_zero_se"));
                return;
            }
            String block=blocks==null?a[c.block]:blocks.find(chr,bp);
            if (block==null || missing(block)) {
                excluded.add(new Exclusion(i,id,"no_block"));
                return;
            }
            double f=Double.NaN;
            if (c.freq>=0 && !missing(a[c.freq])) {
                try {
                    f=number(a[c.freq],"ALT_FREQ");
                    if (!(f>=0 && f<=1)) throw new IOException("ALT_FREQ must be in [0,1] at row "+i);
                } catch (IOException ex) {
                    if (quant) throw ex;
                    f=Double.NaN;
                    invalidFreq++;
                }
            }
            double n=Double.NaN;
            if (quant) {
                if (c.n>=0 && missing(a[c.n])) missingN++;
                else n=samples.value(c.n<0?null:a[c.n]);
            }
            var input=new RapidoModel.Input(block,number(a[c.beta],"BETA"),se,f,n);
            rows.add(new Variant(i,id,chr,bp,token(a[c.ref],"REF"),token(a[c.alt],"ALT"),input));
        }
    }

    private static void analyze(String op,Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w)
            throws IOException {
        boolean plink=op.equals("plink");
        String build=opts.getOrDefault("build","hg19");
        if (!Set.of("hg19","hg38").contains(build)) throw new IOException("Declare hg19 or hg38 for the source assembly");
        RapidoBlocks blocks=(plink||opts.containsKey("blocks"))?RapidoBlocks.read(opts,m):null;
        Object blockHash=m.get("blocks_sha256");
        if (RapidoArchive.HG38.equals(blockHash) && !build.equals("hg38")
                || RapidoArchive.HG19.equals(blockHash) && !build.equals("hg19"))
            throw new IOException("Wrong --build for the supplied RapidoPGS block map");
        if (RapidoArchive.HG38.equals(blockHash))
            w.add("The supplied hg38 package map consists of single positions. Only exact positions match. Check coverage before scoring.");
        else if (blocks!=null && !RapidoArchive.HG19.equals(blockHash))
            w.add("Using a custom map. Check chromosome prefixes, assembly, row order and inclusive endpoints.");
        Data data;
        if (plink) {
            var joined=RapidoPlink.read(opts,m,w);
            if (!joined.binary() && !opts.containsKey("n"))
                throw new IOException("Supply --n for quantitative PLINK data");
            data=new Data(!joined.binary(),Samples.read(opts,!joined.binary()),blocks);
            Columns c=Columns.of(joined.columns(),data.quant,data.samples,blocks);
            for (String[] row:joined.rows()) data.add(row,c);
        } else {
            String trait=required(opts,"trait");
            if (!Set.of("quant","cc").contains(trait)) throw new IOException("Choose --trait quant or cc");
            boolean quant=trait.equals("quant");
            Samples samples=Samples.read(opts,quant);
            var input=input(opts,"input");
            m.put("input_sha256",input.sha256());
            try (var f=open(input.path())) {
                // data.table evaluates n=N against the input columns before the function argument.
                if (quant && samples.column==null && f.getHeaderNames().contains("N")) {
                    w.add("The N column overrides --n in RapidoPGS. Rename the N column to use a fixed sample size.");
                    samples=new Samples(Double.NaN,"N");
                }
                data=new Data(quant,samples,blocks);
                var c=Columns.of(f.getHeaderNames(),quant,data.samples,blocks);
                for (var r:f) {
                    if (!r.isConsistent()) throw new IOException("Inconsistent fields at row "+r.getRecordNumber());
                    data.add(r.values(),c);
                }
                if (c.id<0) w.add("Constructed SNPID as CHR:BP. Check the identifiers against your scoring panel.");
            }
            input.check();
        }
        if (!data.quant && (opts.containsKey("n") || opts.containsKey("n-column")))
            w.add("Case-control single-variant posteriors ignore sample size. Verify the input log odds ratios.");
        if (data.missingN>0) w.add("Omitted "+data.missingN+" missing sample sizes only from sdY estimation. "
                + "These variants still receive posteriors. Verify their sample sizes.");
        if (data.invalidFreq>0) w.add("Marked "+data.invalidFreq+" invalid optional ALT_FREQ values as NA. "
                + "The case-control model ignores frequency. Check frequencies before scoring.");
        if (!data.excluded.isEmpty()) w.add("Omitted "+data.excluded.size()+" of "+data.total+
                " rows. See exclusions.tsv for missing fields, unassigned positions or case-control zero SE.");
        if (data.rows.isEmpty()) throw new IOException("No variants retained. Check coordinates, block map and missing inputs");
        double prior=number(opts.getOrDefault("sd-prior",data.quant?"0.15":"0.2"),"sd-prior");
        double pi=number(opts.getOrDefault("pi","1e-4"),"pi");
        Double filter=opts.containsKey("filter")?number(opts.get("filter"),"filter"):null;
        if (opts.containsKey("recalc") && filter==null) throw new IOException("--recalc requires --filter");
        boolean recalc=switch (opts.getOrDefault("recalc","true")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Set --recalc true or false");
        };
        var fit=RapidoModel.fit(data.rows.stream().map(Variant::input).toList(),data.quant,prior,pi,filter,recalc,w);
        m.put("trait",data.quant?"quant":"cc");
        m.put("build",build);
        m.put("pi_used",data.quant?1e-4:pi);
        m.put("sd_prior",prior);
        m.put("rows_before_assignment",data.total);
        m.put("excluded",data.excluded.size());
        m.put("rows_fitted",data.rows.size());
        m.put("rows_retained",fit.order().length);
        m.put("refitted",filter!=null && recalc);
        if (data.quant) {
            m.put("initial_sdY",fit.initialSdY());
            m.put("sdY",fit.sdY());
        }
        write(data,fit,dir,w);
    }

    private static void write(Data data,RapidoModel.Result fit,Path dir,List<String> w) throws IOException {
        var ids=new HashSet<String>();
        boolean plink=true,aligned=true;
        for (int i:fit.order()) {
            Variant r=data.rows.get(i);
            if (missing(r.id)||missing(r.alt)||!ids.add(r.id)) plink=false;
            if (missing(r.ref)||r.ref.equals(r.alt)) aligned=false;
        }
        if (!plink)
            w.add("Score exports skipped. Supply unique SNPIDs and nonmissing ALT alleles. Review posteriors.tsv.");
        else if (!aligned)
            w.add("Skipped weights.tsv because some REF alleles are missing or equal to ALT. Verify all alleles before using plink.score.");
        try (var excluded=output(dir,"exclusions.tsv","row","SNPID","reason","initial_ppi");
             var post=output(dir,"posteriors.tsv","SNPID","CHR","BP","REF","ALT","BETA","SE","ALT_FREQ","N",
                     "ld.block","initial_ppi","ppi","weight","sdY");
             var score=plink?Files.newBufferedWriter(dir.resolve("plink.score")):null;
             var weights=plink&&aligned?output(dir,"weights.tsv","variant","ea","oa","weight","ea_frequency"):null) {
            for (var e:data.excluded) excluded.printRecord(e.ordinal,e.id,e.reason,"NA");
            for (int i=0;i<data.rows.size();i++) {
                if (Double.isNaN(fit.ppi()[i])) {
                    var r=data.rows.get(i);
                    excluded.printRecord(r.ordinal,r.id,"filtered",fit.initialPpi()[i]);
                }
            }
            for (int i:fit.order()) {
                Variant r=data.rows.get(i);
                var x=r.input;
                double weight=x.beta()*fit.ppi()[i];
                Object af=Double.isNaN(x.frequency())?"NA":x.frequency();
                post.printRecord(r.id,r.chr,r.bp,r.ref,r.alt,x.beta(),x.se(),af,data.quant&&!Double.isNaN(x.n())?x.n():"NA",
                        x.block(),fit.initialPpi()[i],fit.ppi()[i],weight,data.quant?fit.sdY():"NA");
                if (score!=null) score.write(r.id+"\t"+r.alt+"\t"+weight+"\n");
                if (weights!=null) weights.printRecord(r.id,r.alt,r.ref,weight,af);
            }
        }
    }
}
