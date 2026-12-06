/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.phylogeny.NewickReader;
import org.jlinalg.phylogeny.NewickTree;
import org.jlinalg.phylogeny.NewickTree.Node;

/** ggtree 3.2.1 rectangular fortify.phylo geometry in ape node numbering. */
final class GgtreeNative {
    private GgtreeNative() { }

    static Map<String,Object> run(Path input, Map<String,String> opts, Path out) throws IOException {
        boolean ladder = flag(opts,"ladderize",true), right = flag(opts,"right",false);
        boolean labels = flag(opts,"tip-labels",false);
        if (opts.containsKey("tip-label") && opts.containsKey("tip-labels") && !labels)
            throw new IOException("--tip-label conflicts with --tip-labels false");
        String lengthMode = opts.getOrDefault("branch-length","branch.length");
        if (!List.of("branch.length","none").contains(lengthMode))
            throw new IOException("--branch-length requires branch.length or none");
        if (!opts.getOrDefault("layout","rectangular").equals("rectangular"))
            throw new IOException("Native layout supports rectangular trees");
        if (!opts.containsKey("metadata") && (opts.containsKey("tip-label") || opts.containsKey("tip-colour")))
            throw new IOException("Supply --metadata for --tip-label and --tip-colour");
        if (!opts.containsKey("heatmap") && (opts.containsKey("width") || opts.containsKey("offset")))
            throw new IOException("Supply --heatmap for --width and --offset");
        List<String> warnings = new ArrayList<>();
        NewickTree tree;
        try (NewickReader reader = new NewickReader(FollowupSupport.textReader(input))) {
            tree = reader.nextTree();
            if (tree == null || tree.taxa().size() < 2) throw new IOException("Supply a Newick tree with at least two named tips");
            if (reader.nextTree() != null) throw new IOException("Multiple trees found; supply one tree per plot");
        }
        Layout data = new Layout(tree,ladder,right,lengthMode,number(opts,"root-position",0),warnings);
        var annotations = GgtreeNativeAnnotations.read(data,opts,warnings);
        data.write(out,annotations);
        GgtreeNativeSvg.write(out.resolve("figure.svg"),data,annotations,labels || opts.containsKey("tip-label"));
        Map<String,Object> result = new LinkedHashMap<>();
        result.put("layout","rectangular"); result.put("tips",data.tips); result.put("nodes",data.rows.length);
        result.put("segment_rows",data.rows.length*2); result.put("ladderize",ladder); result.put("right",right);
        result.put("x_from_branch_lengths",data.lengthsUsed); result.put("heatmap_tiles",annotations.tiles.size());
        result.put("missing_heatmap_tiles",annotations.tiles.stream().filter(t -> t.missing()).count());
        result.put("metadata_join",annotations.joinType); result.put("metadata_matched_nodes",annotations.matched);
        result.put("warnings",warnings);
        return result;
    }

    static boolean flag(Map<String,String> options,String name,boolean fallback) throws IOException {
        return switch (options.getOrDefault(name,Boolean.toString(fallback))) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--" + name + " requires true or false");
        };
    }
    static double number(Map<String,String> opts,String name,double fallback) throws IOException {
        try {
            double n = Double.parseDouble(opts.getOrDefault(name,Double.toString(fallback)));
            if (Double.isFinite(n)) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("--" + name + " requires a finite number");
    }

    record Row(int parent,int node,String label,boolean tip,Double length,double x,double y,double branch,double angle) { }
    static final List<String> FIELDS = List.of("parent","node","branch.length","label","isTip","x","y","branch","angle");
    static final class Layout {
        final Row[] rows;
        final int tips;
        final boolean lengthsUsed;
        final double minX,maxX,tipMaxX;
        Layout(NewickTree tree,boolean ladder,boolean right,String mode,double root,List<String> warnings) throws IOException {
            tips=tree.taxa().size();
            List<Node> nodes=tree.nodes();
            int size=nodes.size(),ntip=0,ninternal=tips;
            int[] id=new int[size],descendants=new int[size],levels=new int[size];
            boolean anyLength=false,missing=false,hasInternalLabel=false;
            for (Node n:nodes) {
                int k=n.id(); id[k]=n.isLeaf()?++ntip:++ninternal;
                if (n.branchLength()!=null) anyLength=true;
                if (n.parent()>=0 && n.branchLength()==null) missing=true;
                if (!n.isLeaf() && n.label()!=null) hasInternalLabel=true;
            }
            lengthsUsed=anyLength && !missing && mode.equals("branch.length");
            if (anyLength && missing) warnings.add("Some branch lengths are missing. ggtree uses cladogram x coordinates for the whole tree.");
            for (int k=size-1;k>=0;k--) {
                Node n=nodes.get(k);
                if (n.isLeaf()) descendants[k]=1;
                for (int child:n.children()) {
                    descendants[k]+=descendants[child];
                    levels[k]=Math.max(levels[k],levels[child]+1);
                }
            }
            double[] x=new double[size],y=new double[size];
            ArrayDeque<Integer> stack=new ArrayDeque<>(); stack.push(0);
            int tipRank=0;
            while (!stack.isEmpty()) {
                int k=stack.pop(); Node n=nodes.get(k);
                if (lengthsUsed && n.parent()>=0) x[k]=x[n.parent()]+n.branchLength();
                else if (!lengthsUsed) x[k]=levels[0]-levels[k];
                if (n.isLeaf()) { y[k]=++tipRank; continue; }
                List<Integer> children=n.children();
                if (ladder) {
                    children=new ArrayList<>(children);
                    Comparator<Integer> order=Comparator.comparingInt(child -> descendants[child]);
                    children.sort(right?order.reversed():order);
                }
                for (int i=children.size()-1;i>=0;i--) stack.push(children.get(i));
            }
            for (int k=size-1;k>=0;k--) {
                List<Integer> children=nodes.get(k).children();
                if (!children.isEmpty()) {
                    double sum=0;
                    for (int child:children) sum+=y[child];
                    y[k]=sum/children.size();
                }
                x[k]+=root;
                if (!Double.isFinite(x[k])) throw new IOException("Nonfinite cumulative layout coordinate");
            }
            double left=Double.POSITIVE_INFINITY,rightmost=Double.NEGATIVE_INFINITY,tipEdge=Double.NEGATIVE_INFINITY;
            rows=new Row[size];
            for (Node n:nodes) {
                int k=n.id(),p=n.parent()<0?k:n.parent();
                Double length=n.branchLength();
                if (anyLength && length==null) length=0.0;
                String label=tree.labelText(k);
                if (label==null && hasInternalLabel) label="";
                rows[id[k]-1]=new Row(id[p],id[k],label,n.isLeaf(),length,x[k],y[k],(x[k]+x[p])/2,360.0/tips*y[k]);
                left=Math.min(left,x[k]);rightmost=Math.max(rightmost,x[k]);if(n.isLeaf()) tipEdge=Math.max(tipEdge,x[k]);
            }
            minX=left; maxX=rightmost; tipMaxX=tipEdge;
        }
        void write(Path out,GgtreeNativeAnnotations annotation) throws IOException {
            List<String> header=new ArrayList<>(FIELDS); header.addAll(annotation.names);
            List<String[]> nodeRows=new ArrayList<>(),segments=new ArrayList<>();
            for (Row r:rows) {
                var v=new ArrayList<>(Arrays.asList(Integer.toString(r.parent),Integer.toString(r.node),
                        r.length==null?"NA":r.length.toString(),r.label==null?"NA":r.label,r.tip?"TRUE":"FALSE",
                        Double.toString(r.x),Double.toString(r.y),Double.toString(r.branch),Double.toString(r.angle)));
                v.addAll(Arrays.asList(annotation.values[r.node-1]));
                nodeRows.add(v.toArray(String[]::new));
            }
            for (String layer:List.of("horizontal","vertical")) {
                for (Row r:rows) {
                    Row p=rows[r.parent-1];boolean h=layer.equals("horizontal");
                    segments.add(new String[]{layer,Integer.toString(r.node),Integer.toString(r.parent),
                            Double.toString(p.x),Double.toString(h?r.y:p.y),Double.toString(h?r.x:p.x),Double.toString(r.y)});
                }
            }
            FollowupSupport.table(out.resolve("nodes.tsv"),header,nodeRows);
            FollowupSupport.table(out.resolve("segments.tsv"),List.of("layer","node","parent","x","y","xend","yend"),segments);
            if (annotation.hasHeatmap) annotation.writeTiles(out.resolve("heatmap.tsv"));
        }
    }
}
