/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import jdistlib.HyperGeometric;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Assay-specific overrepresentation and membership clustering for P040. */
final class PathwayGroupsCli {
    private PathwayGroupsCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                pathway-groups enrich --input measured.tsv --profile geomx|geomx-display|bulk|hits
                  --gmt sets.gmt --out NEW [--min-overlap 3] [--min-fold 1.5] [--max-p 0.01]
                  [--similarity 0.3] [--max-size 799]
                The input defines all measured genes per group. Use group,gene,log2_fc,p headers
                (bulk ends with padj) or group,gene,selected for binary hits, separated by tabs.
                Supply a versioned gene-set library. --gmt - reads UTF-8 GMT from stdin.
                Check docs/literature/pathway-groups.md for thresholds and correction conventions.
                Missing files skip (3). Malformed input or failed calculations exit 2.
                """);
            return 0;
        }
        try {
            if (!args[0].equals("enrich")) throw new IOException("Select enrich");
            var opt=options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","gmt","profile","min-overlap","min-fold","max-p","similarity","max-size","out"));
            return execute("pathway-groups","enrich",opt,out,err,(d,m,w)->analyze(opt,d,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See pathway-groups --help.");
            return 2;
        }
    }

    record Observation(String gene,double fc,double p,String choice) {}
    record Term(String name,String description,Set<String> genes) {}
    record Test(Term term,int size,BitSet overlap,double fold,double p,boolean keep) {}
    record Cutoffs(int count,int size,double fold,double p,double similarity) {}

    static String select(String mode,double fc,double p) throws IOException {
        if (!Double.isFinite(p) || p<0 || p>1 || !Double.isFinite(fc))
            throw new IOException("Supply finite fold changes and probabilities between zero and one");
        if (p>=0.05 || (Math.abs(fc)<=0.5 && !mode.equals("geomx"))) return "excluded";
        if (fc==0) throw new IOException("A selected gene with zero fold change has no direction");
        return fc>0 ? "positive" : "negative";
    }
    static Map<String,List<Observation>> read(Path file,String mode) throws IOException {
        var groups=new LinkedHashMap<String,List<Observation>>();
        var unique=new HashMap<String,Set<String>>();
        String header=switch(mode) {
            case "hits" -> "group\tgene\tselected";
            case "bulk" -> "group\tgene\tlog2_fc\tpadj";
            case "geomx","geomx-display" -> "group\tgene\tlog2_fc\tp";
            default -> throw new IOException("Choose geomx, geomx-display, bulk or hits");
        };
        try (var r=textReader(file)) {
            if (!header.equals(r.readLine())) throw new IOException("Use tab-separated columns "+header.replace('\t',','));
            int line=1;
            for (String s;(s=r.readLine())!=null;) {
                line++;
                String[] v=s.split("\t",-1);
                if (v.length!=(mode.equals("hits")?3:4) || !identifier(v[0]) || !identifier(v[1])
                        || !unique.computeIfAbsent(v[0],g->new HashSet<>()).add(v[1]))
                    throw new IOException("Missing, ambiguous or repeated gene within group on line "+line);
                Observation ob;
                if (mode.equals("hits")) {
                    String kind=switch(v[2]) {
                        case "1" -> "hits";
                        case "0" -> "excluded";
                        default -> throw new IOException("Use 1 or 0 for selected on line "+line);
                    };
                    ob=new Observation(v[1],0,1,kind);
                } else {
                    double fc=finite(v[2],"log2_fc"),p=finite(v[3],"probability");
                    ob=new Observation(v[1],fc,p,select(mode,fc,p));
                }
                groups.computeIfAbsent(v[0],g->new ArrayList<>()).add(ob);
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply the complete measured background");
        return groups;
    }
    private static boolean identifier(String id) {
        return !id.isBlank() && id.equals(id.strip()) && !id.contains("|");
    }

    static List<Term> library(BufferedReader r) throws IOException {
        var seen=new HashSet<String>();
        var terms=new ArrayList<Term>();
        for (String s;(s=r.readLine())!=null;) {
            String[] v=s.split("\t",-1);
            if (v.length<3 || !identifier(v[0]) || !seen.add(v[0]))
                throw new IOException("Use unique term names, descriptions and members in GMT row "+(terms.size()+1));
            var genes=new LinkedHashSet<String>();
            for (int j=2;j<v.length;j++) {
                if (!identifier(v[j]) || !genes.add(v[j]))
                    throw new IOException("Empty, padded or repeated GMT gene in "+v[0]);
            }
            terms.add(new Term(v[0],v[1],genes));
        }
        if (terms.isEmpty()) throw new IOException("Empty GMT library");
        return terms;
    }

    static double[] adjust(double[] raw,int family) {
        if (family<raw.length) throw new IllegalArgumentException("Family too small");
        Integer[] order=new Integer[raw.length];
        for (int i=0;i<raw.length;i++) order[i]=i;
        Arrays.sort(order,Comparator.comparingDouble(i->raw[i]));
        double[] q=new double[raw.length];
        double last=1;
        for (int i=raw.length-1;i>=0;i--)
            q[order[i]]=last=Math.min(last,raw[order[i]]*((double)family/(i+1)));
        return q;
    }

    static Test test(Term t,Set<String> universe,Map<String,Integer> selected,Cutoffs c) throws IOException {
        int n=0;
        var bits=new BitSet();
        for (String gene:t.genes) {
            if (universe.contains(gene)) n++;
            Integer ix=selected.get(gene);
            if (ix!=null) bits.set(ix);
        }
        int hits=bits.cardinality(),N=universe.size(),draws=selected.size();
        double p=hits==0 ? 1 : HyperGeometric.cumulative(hits-1.0,n,N-n,draws,false,false);
        if (!Double.isFinite(p) || p<0 || p>1) throw new IOException("Unrepresentable hypergeometric probability for "+t.name);
        double fold=hits==0 ? 0 : ((double)hits*N)/((double)n*draws);
        return new Test(t,n,bits,fold,p,hits>=c.count && fold>=c.fold && p<=c.p);
    }

    static double kappa(BitSet a,BitSet b,int n) {
        var t=(BitSet)a.clone();
        t.xor(b);
        double x=a.cardinality(),y=b.cardinality();
        double expectedDisagreement=x+y-2*x*y/n;
        return 1-t.cardinality()/(expectedDisagreement+1e-10);
    }

    private static int pair(int x,int y) {
        int hi=Math.max(x,y);
        return hi*(hi-1)/2+Math.min(x,y);
    }

    // Reciprocal nearest-neighbor chain for average linkage. Equal distances
    // prefer the previous neighbor, then the earliest surviving GMT row.
    // Store the merged cluster at the larger index as in SciPy and fastcluster.
    static int[] clusters(List<Test> tests,int draws,double threshold) throws IOException {
        int n=tests.size();
        if (n>6000) throw new IOException("More than 6000 retained sets. Narrow the library or tighten the filters");
        double[] dist=new double[n*(n-1)/2];
        int[] mass=new int[n],chain=new int[n],parent=new int[n];
        Arrays.fill(mass,1);
        for (int i=0;i<n;i++) {
            parent[i]=i;
            for (int j=0;j<i;j++)
                dist[pair(i,j)]=1-kappa(tests.get(i).overlap,tests.get(j).overlap,draws);
        }
        int length=0;
        for (int remaining=n;remaining>1;) {
            if (length==0) {
                int start=0;
                while (mass[start]==0) start++;
                chain[length++]=start;
            }
            int a=chain[length-1],b=length<2?-1:chain[length-2];
            double best=b<0 ? Double.POSITIVE_INFINITY : dist[pair(a,b)];
            for (int i=0;i<n;i++) if (i!=a && mass[i]>0 && dist[pair(a,i)]<best) {
                best=dist[pair(a,i)];
                b=i;
            }
            if (length==1 || b!=chain[length-2]) {
                chain[length++]=b;
                continue;
            }
            length-=2;
            if (best>1-threshold) {
                // No later average can put either cluster within the cut.
                mass[a]=mass[b]=0;
                remaining-=2;
                continue;
            }
            int keep=Math.max(a,b),drop=Math.min(a,b);
            for (int i=0;i<n;i++) if (i!=a && i!=b && mass[i]>0)
                dist[pair(keep,i)]=(mass[a]*dist[pair(a,i)]+mass[b]*dist[pair(b,i)])/(mass[a]+mass[b]);
            mass[keep]+=mass[drop];
            mass[drop]=0;
            parent[drop]=keep;
            remaining--;
        }
        for (int i=n-1;i>=0;i--) parent[i]=parent[parent[i]];
        return parent;
    }

    static void contrast(String group,String direction,List<Observation> records,List<Term> terms,
                         Cutoffs cut,TableWriter result,TableWriter groups,TableWriter summary,
                         List<String> warnings) throws IOException {
        var universe=new HashSet<String>();
        var selected=new LinkedHashMap<String,Integer>();
        for (Observation ob:records) {
            universe.add(ob.gene);
            if (ob.choice.equals(direction)) selected.put(ob.gene,selected.size());
        }
        var all=new ArrayList<Test>();
        var kept=new ArrayList<Test>();
        for (Term t:terms) {
            Test stat=test(t,universe,selected,cut);
            all.add(stat);
            if (stat.keep) kept.add(stat);
        }
        double[] qa=adjust(all.stream().mapToDouble(Test::p).toArray(),all.size());
        double[] qr=adjust(kept.stream().mapToDouble(t->Math.max(1e-100,t.p)).toArray(),all.size());
        int[] part=clusters(kept,selected.size(),cut.similarity);
        var order=Comparator.comparingDouble(Test::p).thenComparing(Comparator.comparingDouble(Test::fold).reversed())
                .thenComparing(t->t.term.name);
        var leaders=new HashMap<Integer,Test>();
        var counts=new HashMap<Integer,Integer>();
        for (int i=0;i<part.length;i++) {
            leaders.merge(part[i],kept.get(i),(a,b)->order.compare(a,b)<0?a:b);
            counts.merge(part[i],1,Integer::sum);
        }
        var ids=new HashMap<Integer,Integer>();
        for (int key:leaders.keySet().stream().sorted(Comparator.comparing(leaders::get,order)).toList()) {
            ids.put(key,ids.size()+1);
            Test lead=leaders.get(key);
            groups.printRecord(group,direction,ids.get(key),lead.term.name,counts.get(key),lead.p);
        }
        var genes=new ArrayList<>(selected.keySet());
        int j=0;
        for (int i=0;i<all.size();i++) {
            Test t=all.get(i);
            var members=new StringJoiner("|");
            for (int k=t.overlap.nextSetBit(0);k>=0;k=t.overlap.nextSetBit(k+1)) members.add(genes.get(k));
            result.printRecord(group,direction,t.term.name,t.size,t.overlap.cardinality(),t.fold,t.p,qa[i],
                    t.keep?qr[j]:"NA",t.keep?ids.get(part[j]):"NA",t.keep?leaders.get(part[j]).term.name:"NA",members);
            if (t.keep) j++;
        }
        summary.printRecord(group,direction,records.size(),selected.size(),all.size(),kept.size(),leaders.size());
        if (kept.isEmpty()) warnings.add("No retained sets for "+group+" "+direction+
                ". Check gene identifiers, direction and library coverage before interpreting.");
    }

    private static void analyze(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        String mode=required(opt,"profile");
        Cutoffs cut=new Cutoffs(integer(opt,"min-overlap",3,1,Integer.MAX_VALUE),
                integer(opt,"max-size",799,1,Integer.MAX_VALUE),number(opt,"min-fold",1.5),
                number(opt,"max-p",0.01),number(opt,"similarity",0.3));
        if (!(cut.fold>=0 && Double.isFinite(cut.fold) && cut.p>=0 && cut.p<=1 && cut.similarity>=0 && cut.similarity<=1))
            throw new IOException("Require finite nonnegative fold and probabilities and similarity in [0,1]");
        Path file=Path.of(required(opt,"input"));
        if (!Files.isRegularFile(file)) throw new Unavailable("Supply the measured gene table via --input");
        String inputHash=hash(file);
        var records=read(file,mode);
        if (!hash(file).equals(inputHash)) throw new IOException("Measured table changed during reading");
        String gmt=required(opt,"gmt");
        boolean stream=gmt.equals("-");
        if (!stream && !Files.isRegularFile(Path.of(gmt)))
            throw new Unavailable("Supply a readable gene-set library via --gmt");
        var sha=MessageDigest.getInstance("SHA-256");
        InputStream raw=stream?System.in:Files.newInputStream(Path.of(gmt));
        var reader=new BufferedReader(new InputStreamReader(new DigestInputStream(raw,sha),StandardCharsets.UTF_8.newDecoder()));
        List<Term> library;
        try {
            library=library(reader);
        } finally {
            if (!stream) reader.close();
        }
        var terms=library.stream().filter(t->t.genes.size()<=cut.size).toList();
        if (terms.isEmpty()) throw new IOException("No gene sets within --max-size");
        m.put("profile",mode);
        m.put("input_sha256",inputHash);
        m.put("gmt_sha256",HexFormat.of().formatHex(sha.digest()));
        m.put("excluded_large_sets",library.size()-terms.size());
        m.put("min_overlap",cut.count);
        m.put("min_fold",cut.fold);
        m.put("max_size",cut.size);
        m.put("max_p",cut.p);
        m.put("similarity",cut.similarity);
        try (var genes=output(dir,"genes.tsv","group","gene","selection");
             var result=output(dir,"terms.tsv","group","direction","term","size","hits","fold","p","q_all",
                    "q_retained","cluster","representative","members");
             var groups=output(dir,"groups.tsv","group","direction","cluster","representative","terms","p");
             var summary=output(dir,"summary.tsv","group","direction","universe","selected","tests","retained","clusters")) {
            for (var entry:records.entrySet()) {
                for (var ob:entry.getValue()) genes.printRecord(entry.getKey(),ob.gene,ob.choice);
                for (String dirn:mode.equals("hits")?List.of("hits"):List.of("positive","negative"))
                    contrast(entry.getKey(),dirn,entry.getValue(),terms,cut,result,groups,summary,w);
            }
        }
    }
}
