/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class ComplexHeatmapAnnotations {
    record Strip(String name, String[] values, String[] fills, Map<String,String> legend) {}
    static Map<String,LinkedHashMap<String,String>> palette(Map<String,String> options) throws IOException {
        Map<String,LinkedHashMap<String,String>> map=new LinkedHashMap<>();
        if(!options.containsKey("annotation-colors")) return map;
        try(var in=FollowupSupport.textReader(Path.of(options.get("annotation-colors")))) {
            if(!"annotation\tvalue\tcolor".equals(in.readLine())) throw new IOException("Annotation color header must be annotation, value, color");
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=3 || f[0].isBlank() || f[1].isBlank() ||
                    map.computeIfAbsent(f[0],k->new LinkedHashMap<>()).putIfAbsent(f[1],ComplexHeatmapPalette.hex(f[2]))!=null)
                    throw new IOException("Invalid or duplicate annotation color key");
            }
        }
        return map;
    }
    static boolean missing(String s) {return s.isEmpty() || s.equals("NA") || s.equals("NaN");}

    static List<Strip> read(String axis,List<String> ids,Map<String,String> options,
                            Map<String,LinkedHashMap<String,String>> palette) throws IOException {
        String key=axis+"-annotations";
        Set<String> forced=new LinkedHashSet<>();
        if(options.containsKey(axis+"-categorical"))
            Collections.addAll(forced,options.get(axis+"-categorical").split(",",-1));
        if(!options.containsKey(key)) {
            if(!forced.isEmpty()) throw new IOException("Categorical fields require --"+key);
            return List.of();
        }
        var table=ComplexHeatmapNative.frame(Path.of(options.get(key)));
        if(!new HashSet<>(table.ids()).equals(new HashSet<>(ids))) throw new IOException("Annotation IDs must exactly match "+axis+" IDs");
        if(!table.names().containsAll(forced)) throw new IOException("Unknown "+axis+" categorical annotation");
        Map<String,Integer> indexes=new HashMap<>();
        for(int i=0;i<table.ids().size();i++) indexes.put(table.ids().get(i),i);
        List<Strip> strips=new ArrayList<>();
        for(int k=0;k<table.names().size();k++) {
            String name=table.names().get(k);
            String[] values=new String[ids.size()];
            boolean numeric=!forced.contains(name);
            Set<String> observed=new TreeSet<>();
            for(int i=0;i<values.length;i++) {
                String s=table.rows().get(indexes.get(ids.get(i)))[k+1];
                values[i]=s;
                if(missing(s)) continue;
                observed.add(s);
                try {if(!Double.isFinite(Double.parseDouble(s))) throw new IOException("Nonfinite annotation "+name);}
                catch(NumberFormatException ignored){numeric=false;}
            }
            String[] fill=new String[values.length];
            var legend=new LinkedHashMap<String,String>();
            Map<String,String> custom=palette.get(name);
            if(numeric && !observed.isEmpty()) {
                TreeMap<Double,String> stops=new TreeMap<>();
                if(custom==null) {
                    var extrema=observed.stream().mapToDouble(Double::parseDouble).summaryStatistics();
                    stops.put(extrema.getMin(),"#F7FBFF"); stops.put(extrema.getMax(),"#08519C");
                } else {
                    for(var e:custom.entrySet())
                        if(stops.put(Double.parseDouble(e.getKey()),e.getValue())!=null) throw new IOException("Duplicate numeric annotation stop for "+name);
                    if(stops.size()<2) throw new IOException("Continuous annotation "+name+" requires at least two color stops");
                }
                for(var e:stops.entrySet()) legend.put(Double.toString(e.getKey()),e.getValue());
                ComplexHeatmapPalette scale=stops.size()==1?null:ComplexHeatmapNative.scale(stops);
                for(int i=0;i<fill.length;i++) fill[i]=missing(values[i])?ComplexHeatmapPalette.NA:
                        scale==null?stops.firstEntry().getValue():scale.color(Double.parseDouble(values[i]));
            } else {
                String[] colors={"#4E79A7","#F28E2B","#59A14F","#B07AA1","#E15759","#76B7B2","#EDC948","#9C755F"};
                for(String value:observed) {
                    String col=custom==null?colors[legend.size()%colors.length]:custom.get(value);
                    if(col==null) throw new IOException("No supplied color for "+name+" = "+value);
                    legend.put(value,col);
                }
                for(int i=0;i<fill.length;i++) fill[i]=legend.getOrDefault(values[i],ComplexHeatmapPalette.NA);
            }
            strips.add(new Strip(name,values,fill,legend));
        }
        return strips;
    }
    private ComplexHeatmapAnnotations() {}
}
