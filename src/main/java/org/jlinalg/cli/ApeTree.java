/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.jlinalg.phylogeny.NewickTree;

final class ApeTree {
    static final String HELP="""
            ape root --tree FILE.nwk --outgroup LABELS.txt --out NEW [--resolve-root false]
            ape patristic --tree FILE.nwk --out NEW
            root writes rooted.nwk. patristic writes a square distances.tsv with tip identifiers.
            """;
    private record Edge(int to,Double length) { }
    private record Visit(int node,int parent) { }
    private record Frame(int node,int parent,Double length,int next) { }
    private final NewickTree tree;
    private final List<List<Edge>> edges=new ArrayList<>();
    private final List<String> labels=new ArrayList<>();
    private final boolean lengths;
    private final boolean nodeLabels;
    private ApeTree(NewickTree tree) {
        this.tree=tree;
        boolean hasLength=false,hasLabel=false;
        for(var n:tree.nodes()) {
            edges.add(new ArrayList<>());labels.add(tree.labelText(n.id()));
            if(n.parent()>=0 && n.branchLength()!=null) hasLength=true;
            if(!n.isLeaf() && n.label()!=null) hasLabel=true;
        }
        for(var n:tree.nodes()) if(n.parent()>=0) connect(n.id(),n.parent(),n.branchLength());
        lengths=hasLength;nodeLabels=hasLabel;
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        boolean root=args[0].equals("root");
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    root?Set.of("tree","outgroup","out","resolve-root"):Set.of("tree","out"));
            return VariantScoreAnalysis.execute("ape",args[0],options,out,err,(work,m,w)->{
                Path input=ApeCli.input(options,"tree",m);
                NewickTree t=NewickTree.parse(Files.readString(input));
                if(t.taxa().size()<2) throw new IllegalArgumentException("Supply at least two uniquely named tips");
                var tree=new ApeTree(t);
                if(root) {
                    var rows=Files.readAllLines(ApeCli.input(options,"outgroup",m));
                    boolean resolve=FollowupSupport.bool(options,"resolve-root",false);
                    String result=tree.reroot(rows,resolve);
                    if(t.nodes().stream().anyMatch(n->!n.comments().isEmpty()) && !result.equals(t.originalText()))
                        w.add("Tree comments were omitted during reorientation. Taxon and internal labels are carried with their nodes.");
                    Files.writeString(work.resolve("rooted.nwk"),result.stripTrailing()+"\n");
                } else tree.distances(work.resolve("distances.tsv"));
                m.put("tip_count",t.taxa().size());
            });
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See ape --help.");return 2;}
    }
    private void connect(int a,int b,Double length) {
        edges.get(a).add(new Edge(b,length));
        edges.get(b).add(new Edge(a,length));
    }
    private void disconnect(int a,int b) {
        edges.get(a).removeIf(e->e.to()==b);
        edges.get(b).removeIf(e->e.to()==a);
    }
    private void completeLengths() throws IOException {
        for(var n:tree.nodes()) if(n.parent()>=0 && n.branchLength()==null)
            throw new VariantScoreAnalysis.Unavailable("Restore finite branch lengths on all edges for this calculation");
    }
    private void distances(Path output) throws IOException {
        completeLengths();
        var taxa=new ArrayList<>(tree.leafNodes().entrySet());
        try(var writer=Files.newBufferedWriter(output)) {
            writer.write("id");
            for(var tip:taxa) {
                String id=tip.getKey();
                if(id.indexOf('\t')>=0||id.indexOf('\n')>=0||id.indexOf('\r')>=0) throw new IOException("A tip label contains a TSV delimiter");
                writer.write("\t"+id);
            }
            writer.write("\n");
            double[] d=new double[edges.size()];
            for(var tip:taxa) {
                var todo=new ArrayDeque<Visit>();
                todo.push(new Visit(tip.getValue(),-1));d[tip.getValue()]=0;
                while(!todo.isEmpty()) {
                    Visit v=todo.pop();
                    for(Edge edge:edges.get(v.node())) if(edge.to()!=v.parent()) {
                        double sum=d[v.node()]+edge.length();
                        if(!Double.isFinite(sum)) throw new IOException("Path-length accumulation overflowed");
                        d[edge.to()]=sum;todo.push(new Visit(edge.to(),v.node()));
                    }
                }
                writer.write(tip.getKey());
                for(var target:taxa) writer.write("\t"+Double.toString(d[target.getValue()]));
                writer.write("\n");
            }
        }
    }
    private String reroot(List<String> rows,boolean resolve) throws IOException {
        Set<String> group=new HashSet<>(rows);
        if(group.isEmpty() || group.contains("") || group.size()!=rows.size() || !tree.taxa().containsAll(group))
            throw new IllegalArgumentException("Supply unique outgroup labels exactly matching tree tips");
        if(group.size()==tree.taxa().size()) {
            if(resolve) throw new VariantScoreAnalysis.Unavailable("Use root-original for the release-specific unrooting step when every tip is the outgroup");
            return tree.originalText();
        }
        if(tree.nodes().stream().anyMatch(n->n.children().size()==1))
            throw new VariantScoreAnalysis.Unavailable("Use root-original for trees with unary internal nodes");
        if(lengths) completeLengths();
        int old=tree.root(),anchor=-1,other=-1;
        if(group.size()==1) {
            other=tree.leafNodes().get(rows.get(0));anchor=tree.nodes().get(other).parent();
        } else {
            int count=edges.size();
            int[] tips=new int[count],selected=new int[count];
            for(int i=count-1;i>=0;i--) {
                var node=tree.nodes().get(i);
                if(node.isLeaf()) {tips[i]=1;selected[i]=group.contains(node.label())?1:0;}
                if(node.parent()>=0) {tips[node.parent()]+=tips[i];selected[node.parent()]+=selected[i];}
            }
            for(var n:tree.nodes()) if(n.parent()>=0 && !n.isLeaf()) {
                int i=n.id();
                if(selected[i]==0 && tips[i]==tree.taxa().size()-group.size()) {anchor=n.parent();other=i;break;}
                if(selected[i]==group.size() && tips[i]==selected[i]) {anchor=i;other=n.parent();break;}
            }
            if(anchor<0) throw new IllegalArgumentException("The specified outgroup is not monophyletic on this tree");
        }
        if(anchor==old && !resolve) return tree.originalText();
        boolean originalBinary=edges.get(old).size()==2;
        if(originalBinary && anchor==old) {
            if(group.size()==1) {
                if(nodeLabels) throw new VariantScoreAnalysis.Unavailable("Use root-original for version-specific relabeling at an existing labeled binary root");
                return tree.originalText();
            }
            int ingroup=other;
            anchor=edges.get(old).stream().filter(e->e.to()!=ingroup).findFirst().orElseThrow().to();
            other=ingroup;
        }
        if(originalBinary) {
            Edge a=edges.get(old).get(0), b=edges.get(old).get(1);
            if(other==old) other=a.to()==anchor?b.to():a.to();
            disconnect(old,a.to());disconnect(old,b.to());
            Double merged=null;
            if(lengths) {
                merged=a.length()+b.length();
                if(!Double.isFinite(merged)) throw new IOException("Fused basal branches overflowed");
            }
            connect(a.to(),b.to(),merged);
        }
        int newRoot=anchor;
        if(resolve) {
            int adjacent=other;
            Edge prior=edges.get(anchor).stream().filter(e->e.to()==adjacent).findFirst().orElseThrow();
            newRoot=edges.size();edges.add(new ArrayList<>());labels.add(nodeLabels?"Root":null);
            disconnect(anchor,adjacent);connect(newRoot,anchor,lengths?Double.valueOf(0):null);connect(newRoot,adjacent,prior.length());
        }
        Double stem=anchor==old && group.size()==1 ? tree.nodes().get(old).branchLength() : null;
        return render(newRoot,stem);
    }
    private String render(int root,Double stem) {
        StringBuilder text=new StringBuilder();
        var todo=new ArrayDeque<Frame>();todo.push(new Frame(root,-1,stem,0));
        while(!todo.isEmpty()) {
            Frame f=todo.pop();
            var children=edges.get(f.node());
            int n=children.size()-(f.parent()<0?0:1);
            if(f.next()==0 && n>0) text.append('(');
            int i=f.next();
            while(i<children.size() && children.get(i).to()==f.parent()) i++;
            if(i<children.size()) {
                if(f.next()>0) text.append(',');
                Edge edge=children.get(i);
                todo.push(new Frame(f.node(),f.parent(),f.length(),i+1));
                todo.push(new Frame(edge.to(),f.node(),edge.length(),0));
            } else {
                if(n>0) text.append(')');
                String label=labels.get(f.node());if(label!=null) text.append(label);
                if(f.length()!=null) text.append(':').append(f.length());
            }
        }
        return text.append(';').toString();
    }
}
