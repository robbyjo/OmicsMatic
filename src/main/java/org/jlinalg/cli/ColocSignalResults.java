/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.ColocSignalPlan.*;
import static org.jlinalg.cli.ColocSignalRanking.*;
import static org.jlinalg.cli.ColocSignalSnps.*;
import static org.jlinalg.cli.ColocSignalsCli.*;

final class ColocSignalResults {
    private ColocSignalResults() {}

    record Status(String code, String detail) {}
    private static final String HYPOTHESES="comparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4";
    private static final String VARIANTS="comparison\tsignal1\tsignal2\tSNP\tposterior";
    private static final String SUMMARY="group\t"+HYPOTHESES+"\th4_over_h3\th4_given_h3_or_h4\tdecision\n";

    private static String json(String status,int code,int jobs,int admitted,int groups) {
        return "{\"status\":\""+status+"\",\"exit_code\":"+code+",\"comparisons\":"+jobs+
               ",\"admitted_signals\":"+admitted+",\"complete_groups\":"+groups+"}\n";
    }

    static int stop(Path dir,int code,String detail,PrintStream err) {
        String name=code==3?"SKIP3":"FAIL2";
        err.println(name+" "+detail);
        if (dir!=null) {
            try {
                Files.writeString(dir.resolve("WARNINGS.md"),"# "+name+"\n\n"+detail
                        +"\n\nNo results admitted. Do not use partial files.\n");
                Files.writeString(dir.resolve("analysis-status.json"),json(name,code,0,0,0));
            } catch(IOException e) {
                err.println("Cannot save diagnostics. "+message(e));
            }
        }
        return code;
    }

    /** Consume each ordered comparison and discard its staged rows on an upstream failure. */
    private static final class Table implements Closeable {
        private final BufferedReader reader;
        private final int columns;
        private String[] fields;

        Table(Path file,String header,boolean empty) throws IOException {
            columns=header.split("\t").length;
            reader=empty ? new BufferedReader(new StringReader(header)) : Files.newBufferedReader(file);
            try {
                if (!header.equals(reader.readLine())) throw new IOException("Unexpected columns in "+file);
                advance();
            } catch(IOException e) { close(); throw e; }
        }
        void advance() throws IOException {
            String line=reader.readLine();
            fields=line==null?null:line.split("\t",-1);
            if (fields!=null && fields.length!=columns) throw new IOException("Malformed upstream row");
        }
        boolean has(Job j) { return fields!=null && fields[0].equals(j.comparison()); }
        String[] take(Job j) throws IOException {
            if (!has(j)) throw new IOException("Missing or misordered result for "+j.comparison());
            String[] v=fields;
            advance();
            return v;
        }
        void skip(Job j) throws IOException { while(has(j)) advance(); }
        void finish() throws IOException {
            if (fields!=null) throw new IOException("Unexpected trailing upstream rows");
        }
        @Override public void close() throws IOException { reader.close(); }
    }

    private static double numeric(String s) {
        if (s.equals("NA") || s.contains("Inf")) throw new IllegalArgumentException("Nonfinite posterior");
        return Double.parseDouble(s);
    }

    private static Map<Pair,String> process(Job job,Options cfg,Table post,Table snps,Path staged,
                                             StringBuilder warnings) throws IOException {
        var local=new LinkedHashMap<Pair,String>();
        Set<String> keys=new HashSet<>();
        try(var dest=Files.newBufferedWriter(staged)) {
            do {
                String[] r=post.take(job);
                int x=Integer.parseInt(r[1]), y=Integer.parseInt(r[2]), n=Integer.parseInt(r[3]);
                if (n<2 || (cfg.method().equals("susie") ? (x<1 || y<1) : (x!=0 || y!=0))
                        || !keys.add(x+":"+y)) throw new IOException("Unexpected signal ID or SNP count");
                Pair p=new Pair(job.group(),job.comparison(),x,y,numeric(r[4]),numeric(r[5]),
                                numeric(r[6]),numeric(r[7]),numeric(r[8]));
                Decision d=decide(p,cfg.h4(),cfg.odds(),cfg.h4Rule().equals("ge"));
                if (d.pass().equals("UNRESOLVED"))
                    warnings.append("* ").append(job.comparison()).append(" has undefined H4/H3 odds. Check H3 for numerical underflow.\n");
                List<Snp> values=new ArrayList<>();
                for(int i=0;i<n;i++) {
                    String[] v=snps.take(job);
                    if (!v[1].equals(r[1]) || !v[2].equals(r[2])) throw new IOException("Unexpected SNP signal ID");
                    values.add(new Snp(v[3],numeric(v[4])));
                }
                for (Ranked v:rank(values,cfg.coverage()))
                    dest.write(row(job.group(),job.comparison(),x,y,v.snp().id(),v.snp().posterior(),
                            v.rank(),v.cumulative(),v.included() && d.pass().equals("PASS")));
                local.put(p,row(p.group(),p.comparison(),x,y,n,p.h0(),p.h1(),p.h2(),p.h3(),p.h4(),
                                d.ratio(),d.conditional(),d.pass()));
            } while(post.has(job));
        }
        if (snps.has(job)) throw new IOException("Extra conditional SNP rows");
        return local;
    }

    static int publish(List<Job> jobs,Map<String,Status> skipped,Options cfg,Path tmp,Path dir,
                       PrintStream out,PrintStream err) throws IOException {
        var results=new LinkedHashMap<Pair,String>();
        var incomplete=new LinkedHashSet<String>();
        boolean empty=skipped.size()==jobs.size();
        int exit=0;
        var notes=new StringBuilder();
        var comparisons=new StringBuilder("comparison\tgroup\ttrait1\ttrait2\tstatus\tdetail\n");
        Path staged=tmp.resolve("current.tsv");
        try(var status=new Table(tmp.resolve("status.tsv"),"comparison\tstatus\tdetail",empty);
            var post=new Table(tmp.resolve("post.tsv"),HYPOTHESES,empty);
            var snps=new Table(tmp.resolve("snps.tsv"),VARIANTS,empty);
            var variants=Files.newBufferedWriter(tmp.resolve("ranked.tsv"))) {
            variants.write("group\t"+VARIANTS+"\trank\tcumulative\tin_set\n");
            for (Job j:jobs) {
                Status s=skipped.get(j.comparison());
                if (s==null) {
                    String[] fields=status.take(j);
                    s=new Status(fields[1],fields[2]);
                    if(!Set.of("OK","FAIL2","NO_RESULT").contains(s.code()))
                        throw new IOException("Unknown upstream status "+s.code());
                }
                if(s.code().equals("OK")) {
                    try {
                        var pairs=process(j,cfg,post,snps,staged,notes);
                        try(var in=Files.newBufferedReader(staged)) { in.transferTo(variants); }
                        results.putAll(pairs);
                    } catch(IllegalArgumentException e) {
                        s=new Status("FAIL2","Invalid posterior. "+message(e));
                    }
                }
                if(!s.code().equals("OK")) {
                    post.skip(j);
                    snps.skip(j);
                    incomplete.add(j.group());
                    notes.append("* **").append(s.code()).append("** ").append(j.comparison())
                         .append(" — ").append(s.detail()).append('\n');
                    if (s.code().equals("FAIL2")) exit=2;
                    if (s.code().equals("SKIP3") && exit==0) exit=3;
                }
                comparisons.append(row(j.comparison(),j.group(),j.first().id(),j.second().id(),s.code(),s.detail()));
            }
            status.finish();
            post.finish();
            snps.finish();
        }
        List<Pair> top=maxima(new ArrayList<>(results.keySet()),incomplete);
        int groups=(int)top.stream().map(Pair::group).distinct().count();
        Files.writeString(dir.resolve("comparisons.tsv"),comparisons);
        try(var all=Files.newBufferedWriter(dir.resolve("signals.tsv"));
            var best=Files.newBufferedWriter(dir.resolve("maxima.tsv"))) {
            all.write(SUMMARY);
            for(String line:results.values()) all.write(line);
            best.write(SUMMARY);
            for(Pair p:top) best.write(results.get(p));
        }
        Files.copy(tmp.resolve("ranked.tsv"),dir.resolve("snps.tsv"));
        if (!empty && cfg.method().equals("susie"))
            Files.copy(tmp.resolve("sets.tsv"),dir.resolve("susie-sets.tsv"));
        String state=incomplete.isEmpty()?"complete":results.isEmpty()?
                (exit==0?"NO_RESULT":exit==3?"SKIP3":"FAIL2"):"partial";
        String warning="# "+state+" · "+results.size()+" signal comparisons, "+groups+" complete groups\n\n"
            +"Use only OK comparisons. A maximum need not pass the threshold. SNP probabilities are conditional on H4. "
            +"Check the study priors and LD allele coding before interpreting results.\n\n";
        if (!incomplete.isEmpty()) {
            warning+="**Group maxima withheld** for "+String.join(", ",incomplete)+". "
                    +"Restore missing inputs (SKIP3) or resolve errors (FAIL2) and rerun in a fresh directory. "
                    +"NO_RESULT means the model yielded no eligible comparison.\n\n";
        }
        if (cfg.priorMode().equals("exclusive"))
            notes.append("* Exclusive per-SNP priors. Confirm that p1 and p2 exclude shared effects. "
                    + "These priors are used directly even when prior times locus size exceeds one. "
                    + "Check sensitivity before reporting. See docs/literature/coloc-susie.md.\n");
        Path messages=tmp.resolve("warnings.txt");
        if (Files.isRegularFile(messages) && Files.size(messages)>0)
            notes.append(!cfg.engine().equals("native") ? "\n## R warnings\n\n"
                    : cfg.method().equals("susie") ? "\n## Native SuSiE warnings\n\n" : "\n## Native ABF warnings\n\n")
                 .append(Files.readString(messages));
        Files.writeString(dir.resolve("WARNINGS.md"),warning+notes);
        if(!notes.isEmpty() || exit!=0)
            err.println((exit==2?"FAIL2":exit==3?"SKIP3":"WARNING")+" Check comparisons.tsv and WARNINGS.md in "+dir);
        Files.writeString(dir.resolve("analysis-status.json"),json(state,exit,jobs.size(),results.size(),groups));
        out.println(state+" · "+results.size()+" signal comparisons, "+groups+" complete groups. Results in "+dir);
        return exit;
    }
}
