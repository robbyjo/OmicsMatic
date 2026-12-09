/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.random.RandomGenerator;
import org.jlinalg.pedigree.PedigreeIndividual;

/** Mendelian transmission of labeled autosomal founder tracts. */
final class PedSimDrop {
    record Family(List<PedigreeIndividual> members, Map<String,Integer> ids, int[][] parents, int[] order) {}
    record Pair(String first,String second,int left,int right) {}
    record Tract(int end,int founder) {}
    record Diploid(List<Tract> first,List<Tract> second) {
        List<Tract> at(int h) {return h==0 ? first : second;}
    }
    record State(int begin,int end,int copies) {}
    private PedSimDrop() {}

    static Family family(Path path) throws IOException {
        List<PedigreeIndividual> members=new ArrayList<>();
        Map<String,Integer> index=new LinkedHashMap<>();
        try(var table=new OmniPathTable(path)) {
            int id=table.column("id"),father=table.column("father"),mother=table.column("mother");
            for(String[] f;(f=table.next())!=null;) {
                if (PedigreeReader.parent(f[id])==null || !f[id].equals(f[id].strip()) || index.putIfAbsent(f[id],members.size())!=null) {
                    throw new IOException("Use one distinct, nonmissing ID per pedigree row.");
                }
                members.add(new PedigreeIndividual(f[id],PedigreeReader.parent(f[father]),PedigreeReader.parent(f[mother])));
            }
        }
        if (members.isEmpty()) throw new IOException("Provide at least one pedigree member.");
        int[] order=PedigreeReader.ancestryOrder(members,index);
        int[][] parents=new int[members.size()][2]; int[] roles=new int[members.size()];
        for(int i=0;i<members.size();i++) {
            var individual=members.get(i);
            for(int side=0;side<2;side++) {
                String parent=side==0 ? individual.sireId() : individual.damId();
                int id=parent==null ? -1 : index.get(parent); parents[i][side]=id;
                if (id>=0) {
                    if (roles[id]!=0 && roles[id]!=side+1) throw new IOException("A pedigree member appears as both father and mother: "+parent);
                    roles[id]=side+1;
                }
            }
        }
        return new Family(members,index,parents,order);
    }

    static List<Pair> pairs(Path path,Family family) throws IOException {
        var rows=new ArrayList<Pair>(); Set<Long> seen=new HashSet<>();
        try(var table=new OmniPathTable(path)) {
            int first=table.column("id1"),second=table.column("id2");
            for(String[] f;(f=table.next())!=null;) {
                Integer a=family.ids().get(f[first]),b=family.ids().get(f[second]);
                if (a==null || b==null || a.equals(b)) throw new IOException("Each pair must identify two distinct pedigree members.");
                long key=((long)Math.min(a,b)<<32)|Integer.toUnsignedLong(Math.max(a,b));
                if (!seen.add(key)) throw new IOException("A pair occurs more than once, possibly reversed.");
                rows.add(new Pair(f[first],f[second],a,b));
            }
        }
        if (rows.isEmpty()) throw new IOException("Select at least one pair of distinct pedigree members.");
        return rows;
    }

    static Diploid[] chromosome(Family family,PedSimMap map,RandomGenerator rng) {
        var genome=new Diploid[family.members.size()];
        for (int i:family.order) {
            List<Tract> paternal=gamete(i,0,family.parents[i][0],genome,map,rng);
            List<Tract> maternal=gamete(i,1,family.parents[i][1],genome,map,rng);
            genome[i]=new Diploid(paternal,maternal);
        }
        return genome;
    }
    private static List<Tract> gamete(int i,int side,int parent,Diploid[] genome,PedSimMap map,RandomGenerator rng) {
        if (parent<0) return List.of(new Tract(map.last(),2*i+side));
        int start=rng.nextBoolean() ? 1 : 0;
        return transmit(genome[parent],map.first(),map.last(),start,map.breaks(side,rng));
    }

    /** The crossover base belongs to the preceding haplotype; switching starts on the next base. */
    static List<Tract> transmit(Diploid parent,int first,int last,int selected,List<Integer> crossovers) {
        var result=new ArrayList<Tract>();int[] cursor=new int[2];
        int begin=first;
        for(int j=0;j<=crossovers.size();j++) {
            int end=j==crossovers.size() ? last : crossovers.get(j);
            var source=parent.at(selected);
            while (begin<=end) {
                while(source.get(cursor[selected]).end<begin) cursor[selected]++;
                var tract=source.get(cursor[selected]);
                int until=Math.min(end,tract.end);
                var next=new Tract(until,tract.founder);
                if (!result.isEmpty() && result.get(result.size()-1).founder==tract.founder) result.set(result.size()-1,next);
                else result.add(next);
                begin=until+1;
            }
            selected=1-selected;
        }
        return result;
    }

    static List<State> shared(Diploid a,Diploid b,int first,int last) {
        List<List<Tract>> hap=List.of(a.first,a.second,b.first,b.second);
        int[] index=new int[4], founder=new int[4];
        var states=new ArrayList<State>();
        for(int begin=first;begin<=last;) {
            int end=last;
            for(int j=0;j<4;j++) {
                var tr=hap.get(j).get(index[j]);founder[j]=tr.founder;end=Math.min(end,tr.end);
            }
            int copies=(founder[0]==founder[2] && founder[1]==founder[3]) || (founder[0]==founder[3] && founder[1]==founder[2]) ? 2
                    : founder[0]==founder[2] || founder[0]==founder[3] || founder[1]==founder[2] || founder[1]==founder[3] ? 1 : 0;
            if (copies>0) {
                State old=states.isEmpty() ? null : states.get(states.size()-1);
                if (old!=null && old.copies==copies && old.end+1==begin) states.set(states.size()-1,new State(old.begin,end,copies));
                else states.add(new State(begin,end,copies));
            }
            for(int j=0;j<4;j++) if (hap.get(j).get(index[j]).end==end) index[j]++;
            begin=end+1;
        }
        return states;
    }
}
