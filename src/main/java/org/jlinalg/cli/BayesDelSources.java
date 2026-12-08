/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import org.jlinalg.genetics.BigWigMeans;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.BayesDelInputs.*;

final class BayesDelSources {
    private record Target(Key key, Hit hit) {}
    private record Columns(int chr,int pos,int ref,int alt,int[] score,int[] rank,int[] pred) {}
    private BayesDelSources() {}

    static void tables(String spec,String build,Map<Key,Hit> sites,boolean db,boolean add,boolean no,
            Map<String,String> hashes) throws IOException {
        Map<Path,Map<String,TreeMap<Integer,List<Target>>>> files=new LinkedHashMap<>();
        if (!spec.contains("{chrom}")) files.put(Path.of(spec),new LinkedHashMap<>());
        for (var e:sites.entrySet()) {
            Key k=e.getKey();
            if (e.getValue().reason!=null) continue;
            if (spec.contains("{chrom}") && (!k.chr().matches("[a-zA-Z0-9_.-]+") || k.chr().contains("..")))
                throw new IOException("Unsafe chromosome name in score file template: "+k.chr()+".");
            Path file=Path.of(spec.replace("{chrom}",k.chr()));
            files.computeIfAbsent(file,p->new LinkedHashMap<>()).computeIfAbsent(k.chr(),c->new TreeMap<>())
                    .computeIfAbsent(k.pos(),n->new ArrayList<>()).add(new Target(k,e.getValue()));
        }
        for (var e:files.entrySet()) {
            Path file=e.getKey();
            if (!Files.isRegularFile(file)) throw new NoSuchFileException(file.toString());
            checkBuild(file.getFileName().toString(),build);
            hashes.put(file.toString(),FollowupSupport.hash(file));
            readTable(file,e.getValue(),db,add,no,hashes);
        }
    }

    private static Columns columns(String header,boolean db,boolean add,boolean no) throws IOException {
        String[] f=header.split("\t",-1);
        int c=requireColumn(f,"chr","chrom","chromosome"),p=requireColumn(f,db?"pos(1-based)":"start","pos"),
                ref=requireColumn(f,"ref"),alt=requireColumn(f,"alt");
        int[] score={-1,-1},rank={-1,-1},pred={-1,-1};
        for (int m=0;m<2;m++) if (m==0?add:no) {
            String type=m==0?"addAF":"noAF";
            if (db) {
                score[m]=requireColumn(f,"BayesDel_"+type+"_score");
                rank[m]=column(f,"BayesDel_"+type+"_rankscore");
                pred[m]=column(f,"BayesDel_"+type+"_pred");
            } else score[m]=requireColumn(f,"BayesDel_nsfp33a_"+type,"BayesDel_"+type,"BayesDel_"+type+"_score","score");
        }
        return new Columns(c,p,ref,alt,score,rank,pred);
    }

    private static BufferedReader reader(Path p) throws IOException {
        InputStream raw=Files.newInputStream(p);
        try {
            String name=p.toString();
            InputStream stream=name.endsWith(".gz") || name.endsWith(".bgz") || name.endsWith(".bgzf") ? new GZIPInputStream(raw,65536) : raw;
            return new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8));
        } catch (IOException e) {raw.close();throw e;}
    }
    private static void readTable(Path file,Map<String,TreeMap<Integer,List<Target>>> queries,boolean db,boolean add,boolean no,
                                  Map<String,String> hashes) throws IOException {
        Path tbi=Path.of(file+".tbi");
        try (var in=reader(file)) {
            String line;
            do {line=in.readLine();} while (line!=null && (line.isBlank() || line.startsWith("##")));
            if (line==null) throw new IOException("Missing BayesDel score header in "+file+".");
            Columns cols=columns(line,db,add,no);
            if (Files.isRegularFile(tbi)) {
                hashes.put(tbi.toString(),FollowupSupport.hash(tbi));
                try (var tabix=new TabixReader(file.toString(),tbi.toString())) {
                    var names=new HashMap<String,String>();
                    for (String v:tabix.getChromosomes())
                        if (names.put(chromosome(v),v)!=null) throw new IOException("Ambiguous contig aliases in index "+tbi+".");
                    for (var chr:queries.entrySet()) {
                        String name=names.get(chr.getKey());
                        if (name==null) continue;
                        for (int pos:chr.getValue().keySet()) {
                            var it=tabix.query(name,pos-1,pos);
                            if (it!=null) while ((line=it.next())!=null) consume(line,cols,queries);
                        }
                    }
                }
            } else while ((line=in.readLine())!=null) {
                if (!line.isBlank() && !line.startsWith("#")) consume(line,cols,queries);
            }
        }
    }

    private static void consume(String line,Columns c,Map<String,TreeMap<Integer,List<Target>>> queries) throws IOException {
        String[] f=line.split("\t",-1);
        if (Math.max(c.chr(),c.pos())>=f.length) throw new IOException("Missing chromosome/position on a score row.");
        var byPos=queries.get(chromosome(f[c.chr()]));
        if (byPos==null) return;
        var targets=byPos.get(position(f[c.pos()]));
        if (targets==null) return;
        if (Math.max(c.ref(),c.alt())>=f.length) throw new IOException("A matching-position source row lacks REF/ALT.");
        for (Target t:targets) {
            Hit h=t.hit();
            boolean ref=t.key().ref().equalsIgnoreCase(f[c.ref()]);
            for (int m=0;m<2;m++) if (c.score()[m]>=0) {
                if (!ref) {
                    if (h.state[m].equals("no_score")) h.state[m]="source_ref_mismatch";
                    continue;
                }
                if (h.state[m].equals("no_score") || h.state[m].equals("source_ref_mismatch")) h.state[m]="alt_absent";
                if (!t.key().alt().equalsIgnoreCase(f[c.alt()])) continue;
                String s=numericField(f,c.score()[m],false), rank=numericField(f,c.rank()[m],true), pred=field(f,c.pred()[m]);
                if (!Set.of("NA","D","T").contains(pred)) throw new IOException("Invalid dbNSFP BayesDel D/T prediction '"+pred+"'.");
                h.score[m]=merge(h.score[m],s,true,t.key());h.rank[m]=merge(h.rank[m],rank,true,t.key());
                h.pred[m]=merge(h.pred[m],pred,false,t.key());
                h.state[m]=h.score[m].equals("NA")?"score_missing":"scored";
            }
        }
    }

    private static String field(String[] f,int i) throws IOException {
        if (i<0) return "NA";
        if (i>=f.length) throw new IOException("A score row is shorter than its header.");
        String s=f[i].trim();
        return s.isEmpty() || s.equals(".") || s.equalsIgnoreCase("NA") || s.equalsIgnoreCase("NaN")?"NA":s;
    }
    private static String numericField(String[] f,int i,boolean rank) throws IOException {
        String s=field(f,i);
        if (!s.equals("NA")) try {
            double x=Double.parseDouble(s);
            if (!Double.isFinite(x) || (rank && (x<0 || x>1))) throw new NumberFormatException();
        } catch (NumberFormatException e) {throw new IOException("Invalid BayesDel "+(rank?"rankscore":"raw score")+" '"+s+"'.");}
        return s;
    }
    private static String merge(String previous,String next,boolean numeric,Key key) throws IOException {
        if (previous.equals("NA")) return next;
        if (!next.equals("NA") && !(numeric?Double.parseDouble(previous)==Double.parseDouble(next):previous.equals(next)))
            throw new IOException("Conflicting duplicate BayesDel entries for "+key.chr()+":"+key.pos()+" "+key.ref()+">"+key.alt()+". Check source version or file.");
        return previous;
    }

    static void tracks(Path directory,Map<Key,Hit> sites,boolean add,boolean no,Map<String,String> hashes) throws IOException {
        if (!Files.isDirectory(directory)) throw new NoSuchFileException(directory.toString());
        for (int m=0;m<2;m++) if (m==0?add:no) {
            for (String alt:List.of("A","C","G","T")) {
                var targets=sites.entrySet().stream().filter(e->e.getValue().reason==null && e.getKey().alt().equals(alt)).toList();
                if (targets.isEmpty()) continue;
                String prefix=m==0?"MaxAF":"NoAF";
                Path path=directory.resolve(prefix+"BayesDelMut"+alt+".bw");
                if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
                hashes.put(path.toString(),FollowupSupport.hash(path));
                try (var bw=new BigWigMeans(path)) {
                    for (var e:targets) {
                        Key k=e.getKey();Hit h=e.getValue();
                        String chr=k.chr().equals("MT")?"chrM":"chr"+k.chr();
                        Long length=bw.chromosomes().get(chr);
                        if (length==null) {h.state[m]="track_contig_absent";continue;}
                        if (k.pos()>length) {h.state[m]="outside_track";continue;}
                        double x=bw.mean(chr,k.pos()-1,k.pos(),true);
                        if (Double.isNaN(x)) continue;
                        if (!Double.isFinite(x)) throw new IOException("Nonfinite value in "+path+".");
                        h.score[m]=Double.toString(x);h.state[m]="scored";
                    }
                }
            }
        }
    }
}
