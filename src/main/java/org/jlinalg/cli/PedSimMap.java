/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.distribution.GammaDistribution;
import org.apache.commons.math3.random.RandomGenerator;

/** Ped-sim autosomal map, sex-specific meioses, and sex-averaged segment length. */
final class PedSimMap {
    final String name;
    private int[] bp=new int[16];
    private double[][] cm={new double[16],new double[16]};
    private int n;
    private final boolean sexSpecific;
    private final CrossoverModel[] models=new CrossoverModel[2];

    private PedSimMap(String name,boolean sexSpecific) {this.name=name;this.sexSpecific=sexSpecific;}
    int first() {return bp[0];}
    int last() {return bp[n-1];}
    private void add(int pos,double male,double female) throws IOException {
        if (pos<0 || pos==Integer.MAX_VALUE || !Double.isFinite(male) || !Double.isFinite(female)
                || (n>0 && (pos<=bp[n-1] || male<cm[0][n-1] || female<cm[1][n-1]))) {
            throw new IOException("Use increasing bp and finite, nondecreasing male/female cM for chromosome "+name);
        }
        if (n==bp.length) {
            bp=Arrays.copyOf(bp,n*2);
            for (int s=0;s<2;s++) cm[s]=Arrays.copyOf(cm[s],n*2);
        }
        bp[n]=pos;cm[0][n]=male;cm[1][n++]=female;
    }

    private static String nextData(java.io.BufferedReader reader) throws IOException {
        String line;
        while ((line=reader.readLine())!=null) {
            if (!line.isBlank() && !line.stripLeading().startsWith("#")) return line;
        }
        return null;
    }

    static List<PedSimMap> read(Path mapFile,Path interference,RandomGenerator rng) throws IOException {
        var maps=new ArrayList<PedSimMap>();
        Set<String> seen=new HashSet<>(); int width=0;
        try(var input=FollowupSupport.textReader(mapFile)) {
            String line; PedSimMap current=null;
            while((line=nextData(input))!=null) {
                String[] f=line.strip().split("\\s+");
                if ((f.length!=3 && f.length!=4) || (width!=0 && width!=f.length)) throw new IOException("Expected unheaded map columns chromosome bp male_cM [female_cM], with one consistent map format.");
                width=f.length;
                if (current==null || !current.name.equals(f[0])) {
                    if (!f[0].matches("(?:chr)?(?:0?[1-9]|1[0-9]|2[0-2])") || !seen.add(f[0].replaceFirst("^chr","").replaceFirst("^0",""))) {
                        throw new IOException("Supply each human autosome 1–22 in a single contiguous map block.");
                    }
                    current=new PedSimMap(f[0],f.length==4);maps.add(current);
                }
                try {
                    double male=Double.parseDouble(f[2]);
                    current.add(Integer.parseInt(f[1]),male,width==3 ? male : Double.parseDouble(f[3]));
                } catch(NumberFormatException ex) {throw new IOException("Invalid numeric map field for chromosome "+f[0],ex);}
            }
        }
        if (maps.isEmpty() || maps.stream().anyMatch(m->m.n<2)) throw new IOException("Each simulated autosome requires at least two map positions.");
        if (interference!=null) {
            if (width!=4) throw new IOException("The Housworth–Stahl model requires male and female map columns.");
            try(var reader=FollowupSupport.textReader(interference)) {
                for (PedSimMap m:maps) {
                    String line=nextData(reader);String[] f=line==null ? new String[0] : line.strip().split("\\s+");
                    if (f.length!=5 || !m.name.equals(f[0])) throw new IOException("Expected chromosome nu_male p_male nu_female p_female, in the exact map order.");
                    try {
                        for (int sex=0;sex<2;sex++) m.models[sex]=new CrossoverModel(Double.parseDouble(f[1+2*sex]),Double.parseDouble(f[2+2*sex]),rng);
                    } catch(NumberFormatException ex) {throw new IOException("Invalid interference parameters for "+m.name,ex);}
                }
                if (nextData(reader)!=null) throw new IOException("The interference file contains chromosomes beyond the supplied map.");
            }
        }
        return maps;
    }

    double reportCm(int position) {
        int found=Arrays.binarySearch(bp,0,n,position);
        if (found>=0) return average(found);
        int right=-found-1;
        if (right<1 || right==n) throw new IllegalArgumentException("Position outside map");
        int left=right-1;
        return average(left)+(average(right)-average(left))*(position-bp[left])/(bp[right]-bp[left]);
    }
    private double average(int i) {return sexSpecific ? (cm[0][i]+cm[1][i])*0.5 : cm[0][i];}

    int breakpoint(int sex,double absoluteCm) {
        // Locate first strictly greater cM; an exact plateau is placed at its right endpoint.
        int lo=0,hi=n-1;
        while(hi-lo>1) {
            int mid=(lo+hi)>>>1;
            if (cm[sex][mid]<=absoluteCm) lo=mid; else hi=mid;
        }
        double fraction=(absoluteCm-cm[sex][lo])/(cm[sex][hi]-cm[sex][lo]);
        return bp[lo]+(int)(fraction*(bp[hi]-bp[lo]));
    }

    List<Integer> breaks(int sex,RandomGenerator rng) {
        var positions=new ArrayList<Double>();
        double start=cm[sex][0],length=(cm[sex][n-1]-start)/100;
        if (length>0) {
            if (models[sex]==null) poisson(length,1,rng,positions);
            else models[sex].draw(length,rng,positions);
        }
        positions.sort(null);
        var result=new ArrayList<Integer>(positions.size());
        for (double m:positions) {
            double c=start+100*m;
            if (c<cm[sex][n-1]) result.add(breakpoint(sex,c));
        }
        return result;
    }

    private static double advance(double current,double delta) {
        double next=current+delta;
        if (!(next>current) || !Double.isFinite(next)) throw new IllegalArgumentException("Crossover sampling exceeded numeric precision; inspect map and interference parameters.");
        return next;
    }
    private static void poisson(double length,double rate,RandomGenerator rng,List<Double> positions) {
        if (rate==0) return;
        double at=0;
        while(true) {
            double u; do {u=rng.nextDouble();} while(u==0);
            at=advance(at,-Math.log1p(-u)/rate);
            if (at>=length) return;
            positions.add(at);
        }
    }

    private static final class CrossoverModel {
        private final double escape;
        private final boolean poisson;
        private final GammaDistribution spacing, lengthBiased;
        CrossoverModel(double nu,double p,RandomGenerator rng) throws IOException {
            if (!Double.isFinite(nu) || nu<=0 || !(p>=0 && p<=1)) throw new IOException("Each interference shape must be positive and its escape fraction in [0,1].");
            escape=p; poisson=Math.abs(nu-1)<1e-8 || p==1;
            double scale=poisson ? 1 : 1/(2*nu*(1-p));
            if (!Double.isFinite(scale) || scale<=0) throw new IOException("Unrepresentable interference spacing.");
            spacing=poisson ? null : new GammaDistribution(rng,nu,scale);
            lengthBiased=poisson ? null : new GammaDistribution(rng,nu+1,scale);
        }
        void draw(double length,RandomGenerator rng,List<Double> locations) {
            if (poisson) {PedSimMap.poisson(length,1,rng,locations); return;}
            // A stationary renewal observed at a chromosome boundary has a size-biased
            // gamma interval, uniformly split by that boundary. Each chiasma has a
            // one-half chance of falling on the transmitted chromatid.
            double position=lengthBiased.sample()*rng.nextDouble();
            while(position<length) {
                if (rng.nextBoolean()) locations.add(position);
                position=advance(position,spacing.sample());
            }
            PedSimMap.poisson(length,escape,rng,locations);
        }
    }
}
