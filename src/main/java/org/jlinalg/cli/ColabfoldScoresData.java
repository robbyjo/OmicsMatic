/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/** Readers for the model-position axes and rounded confidence fields saved by colabfold_batch. */
final class ColabfoldScoresData {
    private static final String CHAIN_IDS="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    record Chain(String name, int start, int end) { }
    record Axes(List<Chain> chains, String source) {
        Axes { chains=List.copyOf(chains); }
        int length() { return chains.get(chains.size()-1).end(); }
    }
    static final class Block {
        private long cells;
        private double sum;
        private double maximum;
        void add(double value) { cells++; sum+=value; maximum=Math.max(value,maximum); }
        long cells() { return cells; }
        double mean() { return sum/cells; }
        double maximum() { return maximum; }
    }
    record Score(List<Double> plddt, Double ptm, Double iptm, Double maxPae, Block global, Block[][] pairs) {
        double meanPlddt() { return plddt.stream().mapToDouble(Double::doubleValue).average().orElseThrow(); }
    }
    private ColabfoldScoresData() { }

    static Axes a3m(Path file) throws IOException {
        try (BufferedReader in=Files.newBufferedReader(file)) {
            String first=in.readLine();
            if (first==null || !first.startsWith("#")) return null;
            String[] fields=first.substring(1).split("\t",-1);
            if (fields.length!=2) return null;
            String[] lengths=fields[0].split(",",-1), copies=fields[1].split(",",-1);
            if (lengths.length!=copies.length) throw new IOException("A3M lengths and cardinalities differ: "+file);
            List<Chain> chains=new ArrayList<>();
            int end=0;
            for (int i=0;i<lengths.length;i++) {
                int length=positive(lengths[i],"A3M length"), count=positive(copies[i],"A3M chain cardinality");
                if (count>CHAIN_IDS.length()-chains.size()) throw new IOException("A3M exceeds original PDB chain alphabet");
                for (int j=0;j<count;j++) {
                    int next=Math.addExact(end,length);
                    chains.add(new Chain(String.valueOf(CHAIN_IDS.charAt(chains.size())),end+1,next));
                    end=next;
                }
            }
            return new Axes(chains,"a3m");
        }
    }

    /** Preserve source-file chain order even beyond 26 chains; String sorting would reorder the alphabet. */
    static Axes pdb(Path file) throws IOException {
        List<Chain> chains=new ArrayList<>();
        Set<String> visited=new HashSet<>();
        Set<String> residueIds=new HashSet<>();
        String chain=null;
        int start=1, count=0;
        try (BufferedReader in=Files.newBufferedReader(file)) {
            String line;
            while ((line=in.readLine())!=null) {
                if (!line.startsWith("ATOM  ") || line.length()<27 || !line.substring(12,16).trim().equals("CA")) continue;
                String id=line.substring(21,22);
                if (!id.equals(chain)) {
                    if (chain!=null) chains.add(new Chain(chain,start,count));
                    if (!visited.add(id)) throw new IOException("Non-contiguous PDB chain "+id+" in "+file);
                    chain=id;
                    start=count+1;
                    residueIds.clear();
                }
                if (!residueIds.add(line.substring(22,27))) throw new IOException("Duplicate C-alpha residue in "+file);
                count++;
            }
        }
        if (chain==null) throw new IOException("No C-alpha residues in paired ColabFold PDB "+file);
        chains.add(new Chain(chain,start,count));
        return new Axes(chains,"pdb");
    }

    static int positive(String value,String name) throws IOException {
        try {
            int i=Integer.parseInt(value);
            if (i>0) return i;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid "+name+": "+value);
    }
    static Score read(Path file, Axes axes) throws IOException {
        List<Double> confidence=new ArrayList<>();
        Double ptm=null, iptm=null, maxPae=null;
        Block global=null;
        Block[][] pairs=null;
        int size=0;
        Set<String> seen=new HashSet<>();
        try (JsonReader r=new JsonReader(Files.newBufferedReader(file))) {
            r.setStrictness(Strictness.STRICT);
            r.beginObject();
            while (r.hasNext()) {
                String key=r.nextName();
                if (!seen.add(key)) throw new IOException("Duplicate score JSON field "+key+" in "+file);
                switch (key) {
                    case "plddt" -> {
                        r.beginArray();
                        while (r.hasNext()) confidence.add(number(r,100,key));
                        r.endArray();
                    }
                    case "ptm" -> ptm=number(r,1,key);
                    case "iptm" -> iptm=number(r,1,key);
                    case "max_pae" -> maxPae=number(r,Double.MAX_VALUE,key);
                    case "pae" -> {
                        int n=axes==null?0:axes.chains().size();
                        pairs=new Block[n][n];
                        for (int i=0;i<n;i++) for (int j=0;j<n;j++) pairs[i][j]=new Block();
                        global=new Block();
                        int width=-1, y=0, alignment=0;
                        r.beginArray();
                        while (r.hasNext()) {
                            if (axes!=null && y>=axes.length()) throw new IOException("PAE exceeds the supplied chain axis");
                            if (n>0 && y==axes.chains().get(alignment).end()) alignment++;
                            int x=0,evaluated=0;
                            r.beginArray();
                            while (r.hasNext()) {
                                if (n>0 && x>=axes.length()) throw new IOException("PAE exceeds the supplied chain axis");
                                if (n>0 && x==axes.chains().get(evaluated).end()) evaluated++;
                                double value=number(r,Double.MAX_VALUE,key);
                                global.add(value);
                                if (n>0) pairs[alignment][evaluated].add(value);
                                x++;
                            }
                            r.endArray();
                            if (width<0) width=x;
                            if (width!=x) throw new IOException("Non-rectangular PAE matrix in "+file);
                            y++;
                        }
                        r.endArray();
                        if (width!=y || y==0) throw new IOException("Expected nonempty square PAE matrix in "+file);
                        size=y;
                    }
                    default -> r.skipValue();
                }
            }
            r.endObject();
            if (r.peek()!=JsonToken.END_DOCUMENT) throw new IOException("Trailing score JSON content in "+file);
        } catch (IllegalStateException | NumberFormatException e) {
            throw new IOException("Invalid score JSON in "+file+": "+e.getMessage(),e);
        }
        if (confidence.isEmpty()) throw new IOException("Missing or empty per-residue plddt in "+file);
        if (global!=null && size!=confidence.size() || axes!=null && axes.length()!=confidence.size())
            throw new IOException("pLDDT, PAE, and chain axis lengths disagree in "+file);
        if (maxPae!=null && global!=null && Math.abs(global.maximum()-maxPae)>0.0050001)
            throw new IOException("max_pae conflicts with the rounded PAE matrix in "+file);
        return new Score(confidence,ptm,iptm,maxPae,global,pairs);
    }

    private static double number(JsonReader r, double upper,String field) throws IOException {
        if (r.peek()!=JsonToken.NUMBER) throw new IOException("Expected numeric "+field+" at "+r.getPath());
        double value=r.nextDouble();
        if (!Double.isFinite(value) || value<0 || value>upper) throw new IOException("Out-of-range "+field+" at "+r.getPath());
        return value;
    }
}
