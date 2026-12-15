/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Complete linkage with R hclust ties and ComplexHeatmap mean-weighted rotation. */
final class ComplexHeatmapOrder {
    record Node(int leaf, int step, double weight, double height, Node left, Node right) {}
    record Slice(String group, List<Integer> indices, Node tree) {}
    record Axis(List<Slice> slices, List<Integer> order) {}

    static Axis axis(List<String> ids, double[][] profiles, Map<String,String> options, String axis) throws IOException {
        boolean cluster=ComplexHeatmapNative.flag(options,"cluster-"+axis+"s",!options.containsKey(axis+"-order"));
        List<Integer> order=new ArrayList<>();
        if (options.containsKey(axis+"-order")) {
            if(cluster) throw new IOException("Explicit "+axis+" order requires clustering that axis to be disabled");
            Map<String,Integer> lookup=new HashMap<>();
            for(int i=0;i<ids.size();i++) lookup.put(ids.get(i),i);
            try(var reader=FollowupSupport.textReader(Path.of(options.get(axis+"-order")))) {
                for(String line;(line=reader.readLine())!=null;) {
                    Integer i=lookup.remove(line);
                    if(i==null) throw new IOException("Duplicate or unknown "+axis+" order ID: "+line);
                    order.add(i);
                }
            }
            if(!lookup.isEmpty()) throw new IOException("Incomplete "+axis+" order: "+lookup.size()+" IDs omitted");
        } else for(int i=0;i<ids.size();i++) order.add(i);
        Map<String,String> groups=new HashMap<>();
        if(options.containsKey(axis+"-split")) {
            try(var reader=FollowupSupport.textReader(Path.of(options.get(axis+"-split")))) {
                if(!"id\tgroup".equals(reader.readLine())) throw new IOException("Split header must be id and group");
                for(String line;(line=reader.readLine())!=null;) {
                    String[] row=line.split("\t",-1);
                    if(row.length!=2 || row[1].isBlank() || groups.putIfAbsent(row[0],row[1])!=null)
                        throw new IOException("Invalid or duplicate "+axis+" split row");
                }
            }
            if(!groups.keySet().equals(new HashSet<>(ids))) throw new IOException("Split IDs must exactly match "+axis+" IDs");
        }
        Map<String,List<Integer>> members=new LinkedHashMap<>();
        for(int i:order) members.computeIfAbsent(groups.getOrDefault(ids.get(i),""),k->new ArrayList<>()).add(i);
        List<Slice> slices=new ArrayList<>();
        List<Integer> flat=new ArrayList<>();
        for(var entry:members.entrySet()) {
            List<Integer> idx=entry.getValue();
            Node tree=cluster?cluster(profiles,idx):null;
            if(tree!=null) {
                idx=new ArrayList<>();
                ArrayDeque<Node> stack=new ArrayDeque<>();
                stack.push(tree);
                while(!stack.isEmpty()) {
                    Node node=stack.pop();
                    if(node.leaf>=0) idx.add(node.leaf);
                    else {stack.push(node.right); stack.push(node.left);}
                }
            }
            slices.add(new Slice(entry.getKey(),idx,tree));
            flat.addAll(idx);
        }
        return new Axis(slices,flat);
    }

    private static double mean(double[] a) {
        double sum=0, error=0; int n=0;
        for(double x:a) if(!Double.isNaN(x)) {
            double t=sum+x;
            error+=Math.abs(sum)>=Math.abs(x)?(sum-t)+x:(x-t)+sum;
            sum=t; n++;
        }
        return (sum+error)/n;
    }
    private static double distance(double[] a,double[] b) throws IOException {
        double sum=0; int count=0;
        for(int k=0;k<a.length;k++) {
            double d=a[k]-b[k];
            if(!Double.isNaN(d)) {sum+=d*d; count++;}
        }
        if(count==0) throw new IOException("Two clustered profiles have no shared observed dimensions");
        double value=Math.sqrt(count==a.length?sum:sum/((double)count/a.length));
        if(!Double.isFinite(value)) throw new IOException("Nonfinite Euclidean distance; rescale the matrix");
        return value;
    }

    private static Node cluster(double[][] x,List<Integer> ids) throws IOException {
        int n=ids.size();
        Node[] roots=new Node[n];
        // Keep the lower input slot for a merged cluster, as in stats::hclust.
        double[][] right=new double[n][];
        int[] nearest=new int[n];
        for(int i=0;i<n;i++) {
            int id=ids.get(i);
            roots[i]=new Node(id,0,-mean(x[id]),0,null,null);
            right[i]=new double[n-i-1];
            for(int j=i+1;j<n;j++) right[i][j-i-1]=distance(x[id],x[ids.get(j)]);
        }
        for(int i=0;i<n;i++) nearest[i]=nearest(i,roots,right[i]);
        for(int step=1;step<n;step++) {
            int i=-1; double best=Double.POSITIVE_INFINITY;
            for(int k=0;k<n;k++) if(roots[k]!=null && nearest[k]>=0) {
                double d=right[k][nearest[k]-k-1];
                if(d<best) {best=d; i=k;}
            }
            if(i<0) throw new IOException("No finite merge available");
            int j=nearest[i];
            Node a=roots[i], b=roots[j];
            // Singleton first, then earlier merge. Equal reordering weights preserve that orientation.
            if(a.step>b.step || (a.step==b.step && a.leaf>b.leaf)) {Node swap=a; a=b; b=swap;}
            if(a.weight>b.weight) {Node swap=a; a=b; b=swap;}
            roots[i]=new Node(-1,step,a.weight/2+b.weight/2,best,a,b);
            roots[j]=null;
            for(int k=0;k<n;k++) if(k!=i && roots[k]!=null) {
                int left=Math.min(i,k), d=Math.abs(i-k)-1;
                right[left][d]=Math.max(right[left][d],right[Math.min(j,k)][Math.abs(j-k)-1]);
            }
            for(int k=0;k<n;k++) if(roots[k]!=null && (k==i || nearest[k]==i || nearest[k]==j))
                nearest[k]=nearest(k,roots,right[k]);
        }
        return roots[0];
    }
    private static int nearest(int i,Node[] roots,double[] d) {
        int ret=-1; double min=Double.POSITIVE_INFINITY;
        for(int j=i+1;j<roots.length;j++) if(roots[j]!=null && d[j-i-1]<min) {
            min=d[j-i-1]; ret=j;
        }
        return ret;
    }
    private ComplexHeatmapOrder() {}
}
