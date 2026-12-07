/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.Locale;
import java.util.regex.Pattern;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

/** Source-keyed annotation, full tip-grid gheatmap gathering, and scale colour values. */
final class GgtreeNativeAnnotations {
    record Tile(String label,String variable,String value,double x,double y,double width,double height,String fill) {
        boolean missing() { return absent(value); }
    }
    record Legend(String title,Scale scale) { }
    final List<Legend> legends=new ArrayList<>();
    List<String> names = List.of();
    String[][] values;
    final List<Tile> tiles=new ArrayList<>();
    String joinType="none";
    int matched;
    boolean hasHeatmap;
    String[] display,tipColours;

    private GgtreeNativeAnnotations(GgtreeNative.Layout layout) {
        int n=layout.rows.length;
        values=new String[n][0]; display=new String[n];
        for (var row:layout.rows) display[row.node()-1]=row.label();
    }

    static GgtreeNativeAnnotations read(GgtreeNative.Layout layout,Map<String,String> opts,List<String> warnings) throws IOException {
        var a=new GgtreeNativeAnnotations(layout);
        if (opts.containsKey("metadata")) a.attach(layout,opts,warnings);
        if (opts.containsKey("heatmap")) a.heatmap(layout,opts,warnings);
        return a;
    }

    private static boolean absent(String v) { return v==null || v.isEmpty() || v.equals("NA") ; }
    private void attach(GgtreeNative.Layout layout,Map<String,String> opts,List<String> warnings) throws IOException {
        try (var table=new OmniPathTable(Path.of(opts.get("metadata")))) {
            List<String> header=table.header();
            boolean byNode=header.contains("node");
            joinType=byNode?"node":"label";
            int key=byNode?header.indexOf("node"):0;
            List<Integer> keep=new ArrayList<>();
            List<String> columns=new ArrayList<>();
            for (int i=0;i<header.size();i++) {
                if (i==key) continue;
                if (GgtreeNative.FIELDS.contains(header.get(i))) {
                    if (byNode) continue;
                    throw new IOException("Rename metadata field '" + header.get(i) + "' before a label join; the original join suffixes a tree geometry field");
                }
                columns.add(header.get(i)); keep.add(i);
            }
            names=List.copyOf(columns);
            Map<String,String[]> rows=new LinkedHashMap<>();
            int color=optionColumn(columns,opts,"tip-colour"),label=optionColumn(columns,opts,"tip-label");
            ColumnType sourceColour=new ColumnType();
            int duplicates=0;
            String[] r;
            while ((r=table.next())!=null) {
                if (color>=0) sourceColour.observe(r[keep.get(color)]);
                String id=r[key];
                if (byNode && !absent(id)) {
                    try { id=Integer.toString(Integer.parseInt(id)); }
                    catch (NumberFormatException ex) { throw new IOException("Metadata node IDs must be integers",ex); }
                }
                if (rows.putIfAbsent(id,r)!=null) duplicates++;
            }
            if (duplicates>0) warnings.add("Metadata has " + duplicates + " repeated join keys. The first matching row per tree node was retained.");
            HashSet<String> usedKeys=new HashSet<>();
            values=new String[layout.rows.length][columns.size()];
            String[] hues=new String[layout.rows.length];
            for (var n:layout.rows) {
                int i=n.node()-1;
                String id=byNode?Integer.toString(n.node()):n.label();
                String[] raw=rows.get(id==null?"NA":id);
                if (raw!=null) { matched++;usedKeys.add(id==null?"NA":id); }
                for (int j=0;j<columns.size();j++) values[i][j]=raw==null?"NA":raw[keep.get(j)];
                if (label>=0) display[i]=values[i][label];
                if (color>=0 && n.tip()) hues[i]=sourceColour.encode(values[i][color],sourceColour.kind());
            }
            if (rows.size()>usedKeys.size()) warnings.add((rows.size()-usedKeys.size())+" metadata keys did not match a node.");
            if (color>=0) {
                List<String> tipValues=Arrays.stream(layout.rows).filter(GgtreeNative.Row::tip).map(n -> hues[n.node()-1]).toList();
                Scale scale=new Scale(tipValues,sourceColour.kind().numeric(),"#132B43","#56B1F7","#7F7F7F");
                legends.add(new Legend("Tip colour · "+opts.get("tip-colour"),scale));
                tipColours=new String[hues.length];
                for (var n:layout.rows) if (n.tip()) tipColours[n.node()-1]=scale.colour(hues[n.node()-1]);
            }
        }
    }

    private static int optionColumn(List<String> cols,Map<String,String> opts,String key) throws IOException {
        if (!opts.containsKey(key)) return -1;
        int col=cols.indexOf(opts.get(key));
        if (col<0) throw new IOException("--" + key + " requires an attached metadata field: " + opts.get(key));
        return col;
    }

    private void heatmap(GgtreeNative.Layout layout,Map<String,String> opts,List<String> warnings) throws IOException {
        hasHeatmap=true;
        try (var source=new OmniPathTable(Path.of(opts.get("heatmap")))) {
            List<String> header=source.header();
            if (header.size()<2) throw new IOException("Heatmap requires a tip key and at least one measurement column");
            for (String s:header.subList(1,header.size()))
                if (List.of("y","lab").contains(s)) throw new IOException("Rename heatmap field " + s + " reserved by gheatmap");
            Map<String,String[]> rows=new HashMap<>();
            ColumnType[] sourceTypes=new ColumnType[header.size()];
            Arrays.setAll(sourceTypes,i -> new ColumnType());
            String[] r;
            while ((r=source.next())!=null) {
                for (int col=1;col<r.length;col++) sourceTypes[col].observe(r[col]);
                if (r[0].isEmpty() || rows.putIfAbsent(r[0],r)!=null) throw new IOException("Heatmap row names must be nonempty and unique: " + r[0]);
            }
            var tips=Arrays.stream(layout.rows).filter(GgtreeNative.Row::tip).sorted(Comparator.comparingDouble(GgtreeNative.Row::y)).toList();
            double width=GgtreeNative.number(opts,"width",1)*(layout.maxX-layout.minX)/(header.size()-1);
            if (width<0 || !Double.isFinite(width)) throw new IOException("Heatmap tile width must be finite and nonnegative");
            double start=layout.tipMaxX+GgtreeNative.number(opts,"offset",0);
            Kind gathered=Kind.LOGICAL;
            for (int col=1;col<header.size();col++)
                if (sourceTypes[col].kind().ordinal()>gathered.ordinal()) gathered=sourceTypes[col].kind();
            List<String> training=new ArrayList<>();
            int matchedTips=0;
            for (var tip:tips) {
                String[] raw=rows.get(tip.label());
                if (raw!=null) {
                    matchedTips++;
                    for (int col=1;col<header.size();col++) training.add(sourceTypes[col].encode(raw[col],gathered));
                }
            }
            if (matchedTips<tips.size()) warnings.add((tips.size()-matchedTips)+" tips have no heatmap row. Their tiles retain missing values.");
            if (matchedTips<rows.size()) warnings.add((rows.size()-matchedTips)+" heatmap row names did not match tips.");
            Scale scale=new Scale(training,gathered.numeric(),"#00FF00","#FF0000","none");
            if (matchedTips<tips.size()) scale.hasMissing=true;
            if (!scale.hasObserved)
                warnings.add("All plotted heatmap cells are missing. The SVG contains transparent tiles. The original 3.2.1 discrete heatmap renderer can fail to train a hue palette without observed levels.");
            legends.add(new Legend("Heatmap value",scale));
            for (int col=1;col<header.size();col++) for (var tip:tips) {
                String[] raw=rows.get(tip.label());
                String value=raw==null?"NA":sourceTypes[col].encode(raw[col],gathered);
                tiles.add(new Tile(tip.label(),header.get(col),value,start+col*width,tip.y(),width,1,scale.colour(value)));
            }
        }
    }

    void writeTiles(Path path) throws IOException {
        try (var w=java.nio.file.Files.newBufferedWriter(path)) {
            FollowupSupport.row(w,new String[]{"label","variable","value","x","y","width","height","fill"});
            for (var t:tiles) FollowupSupport.row(w,new String[]{t.label,t.variable,t.value,Double.toString(t.x),Double.toString(t.y),
                    Double.toString(t.width),Double.toString(t.height),t.fill});
        }
    }

    private enum Kind {
        LOGICAL,INTEGER,REAL,TEXT;
        boolean numeric() { return this==INTEGER || this==REAL; }
    }

    /** R read.delim infers each whole source column, then tidyr gathers using the common type. */
    private static final class ColumnType {
        private static final Pattern INTEGER=Pattern.compile("[+-]?[0-9]+");
        private static final MathContext DIGITS=new MathContext(15,RoundingMode.HALF_EVEN);
        boolean logical=true,integer=true,real=true;

        void observe(String raw) {
            if (absent(raw)) return;
            String s=raw.strip();
            logical &= s.equals("T") || s.equals("TRUE") || s.equals("F") || s.equals("FALSE");
            if (integer) {
                try { integer=INTEGER.matcher(s).matches() && Integer.parseInt(s)!=Integer.MIN_VALUE; }
                catch (NumberFormatException e) { integer=false; }
            }
            if (real) {
                try { GgraphGradient.value(s); }
                catch (NumberFormatException e) { real=false; }
            }
        }
        Kind kind() { return logical?Kind.LOGICAL:integer?Kind.INTEGER:real?Kind.REAL:Kind.TEXT; }

        String encode(String raw,Kind gathered) {
            if (absent(raw)) return "NA";
            String s=raw.strip();
            return switch (kind()) {
                case TEXT -> raw;
                case LOGICAL -> {
                    boolean yes=s.equals("TRUE") || s.equals("T");
                    yield gathered.numeric()?(yes?"1":"0"):(yes?"TRUE":"FALSE");
                }
                case INTEGER -> Integer.toString(Integer.parseInt(s));
                case REAL -> {
                    double x=GgraphGradient.value(s);
                    if (Double.isNaN(x)) yield "NA";
                    if (!Double.isFinite(x)) yield x>0?"Inf":"-Inf";
                    yield gathered==Kind.TEXT?rCharacter(x):s;
                }
            };
        }
        private static String rCharacter(double x) {
            if (x==0) return "0";
            BigDecimal n=new BigDecimal(x,DIGITS).stripTrailingZeros();
            int exponent=n.precision()-n.scale()-1;
            String scientific=n.movePointLeft(exponent).toPlainString()
                    +String.format(Locale.ROOT,"e%+03d",exponent);
            String plain=n.toPlainString();
            return plain.length()<=scientific.length()?plain:scientific;
        }
    }

    static final class Scale {
        final Map<String,String> levels=new LinkedHashMap<>();
        final GgraphGradient.Lab low,high;
        final String missing;
        double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
        boolean continuous=true,hasMissing,hasObserved;
        Scale(List<String> values,boolean numericSource,String low,String high,String missing) {
            continuous=numericSource;
            this.low=GgraphGradient.Lab.from(low);this.high=GgraphGradient.Lab.from(high);this.missing=missing;
            TreeSet<String> categories=new TreeSet<>();
            for (String s:values) {
                if (absent(s)) { hasMissing=true;continue; }
                hasObserved=true;
                categories.add(s);
                try {
                    double x=GgraphGradient.value(s);
                    if (Double.isFinite(x)) { min=Math.min(min,x);max=Math.max(max,x); }
                } catch (NumberFormatException e) { continuous=false; }
            }
            if (!continuous) {
                int i=0;
                for (String s:categories) levels.put(s,hue(15+360.0*i++/categories.size()));
            }
        }
        String at(double fraction) { return low.interpolate(high,fraction); }
        String colour(String s) {
            if (absent(s)) return missing;
            if (!continuous) return levels.get(s);
            double x=GgraphGradient.value(s);
            if (Double.isNaN(x)) return missing;
            double fraction=x==Double.POSITIVE_INFINITY?1:x==Double.NEGATIVE_INFINITY?0:
                    GgraphGradient.zeroRange(min,max)?.5:(x-min)/(max-min);
            return at(fraction);
        }
        /** R grDevices HCL default hue palette (C=100,L=65), D65, sRGB with fixup. */
        private static String hue(double angle) {
            double h=Math.toRadians(angle),L=65;
            double u=100*Math.cos(h)/(13*L)+4*95.047/(95.047+15*100+3*108.883);
            double v=100*Math.sin(h)/(13*L)+9*100/(95.047+15*100+3*108.883);
            double y=Math.pow((L+16)/116,3),x=9*y*u/(4*v),z=y*(12-3*u-20*v)/(4*v);
            return String.format(java.util.Locale.ROOT,"#%02X%02X%02X",rgb(3.240479*x-1.537150*y-.498535*z),
                    rgb(-.969256*x+1.875992*y+.041556*z),rgb(.055648*x-.204043*y+1.057311*z));
        }
        private static int rgb(double value) {
            double gamma=value<=.00304?12.92*value:1.055*Math.pow(value,1/2.4)-.055;
            return (int)Math.round(255*Math.max(0,Math.min(1,gamma)));
        }
    }
}
