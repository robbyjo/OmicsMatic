/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

/** Interprets the aesthetics of a Cartesian plot. */
final class Ggplot2Table {
    record Row(int index, int panel, int group, double x, double y, String colour, String fill,
               double xmin,double xmax,double ymin,double ymax,double weight) {}
    final List<Row> rows;
    final List<String> panels;
    final Axis x, y, colour, fill;

    private static boolean missing(String s) { return s.isEmpty() || s.equals("NA"); }
    static final class Axis {
        final String name, transform;
        final boolean factor;
        final List<String> levels;
        final Map<String,Integer> codes=new HashMap<>();
        final double lo,hi;
        Axis(String key,String name,List<String> data,Map<String,String> opt,boolean aesthetic) throws IOException {
            this.name=name;
            String type=opt.getOrDefault(key+"-type","auto");
            if (!Set.of("auto","factor","numeric").contains(type)) throw new IOException("Invalid "+key+" type");
            String order=opt.get(key+"-levels");
            boolean appearance=key.equals("x")&&opt.containsKey("x-order");
            if(appearance && (!"appearance".equals(opt.get("x-order"))||order!=null))
                throw new IOException("Choose --x-order appearance or --x-levels, without combining them");
            if ((order!=null || appearance) && type.equals("numeric")) throw new IOException("Factor levels conflict with numeric "+key);
            factor=appearance || order!=null || type.equals("factor") || type.equals("auto") && data.stream().anyMatch(s->!missing(s)&&!numeric(s));
            boolean numericCategories=order==null && (key.equals("group")||key.equals("facet"))
                    && data.stream().allMatch(s->missing(s)||numeric(s));
            var observed=numericCategories ? new TreeSet<String>(Comparator.comparingDouble(Double::parseDouble)) : new TreeSet<String>();
            if (factor) {
                for (String s:data) if (!missing(s)) observed.add(s);
                if (appearance) levels=List.copyOf(new LinkedHashSet<>(data));
                else if (order==null) levels=List.copyOf(observed);
                else {
                    var declared=List.of(order.split(",",-1));
                    if (new HashSet<>(declared).size()!=declared.size() || declared.stream().anyMatch(Ggplot2Table::missing)
                            || !declared.containsAll(observed)) throw new IOException("Supply each observed "+key+" level exactly once");
                    levels=declared.stream().filter(observed::contains).toList();
                }
                for (int i=0;i<levels.size();i++) codes.put(levels.get(i),i+1);
                if(numericCategories) {
                    var byValue=new HashMap<Double,Integer>();
                    for(String v:levels)byValue.put(Double.parseDouble(v),codes.get(v));
                    for(String v:data)if(!missing(v))codes.put(v,byValue.get(Double.parseDouble(v)));
                }
            } else levels=List.of();
            transform=opt.getOrDefault(key+"-transform","identity");
            if (!Set.of("identity","log10","log2","log1p","sqrt","reverse").contains(transform)
                    || factor&&!transform.equals("identity")) throw new IOException("Incompatible "+key+" scale transform "+transform);
            String limits=opt.get(key+"-limits");
            if (limits==null) {lo=Double.NEGATIVE_INFINITY;hi=Double.POSITIVE_INFINITY;}
            else {
                var bits=limits.split(",",-1);
                if(factor || bits.length!=2 || !numeric(bits[0]) || !numeric(bits[1])) throw new IOException("Expected two finite numeric "+key+" limits");
                double a=Double.parseDouble(bits[0]),b=Double.parseDouble(bits[1]);
                if (!(a<b)) throw new IOException("Expected increasing "+key+" limits in original units");
                lo=a;hi=b;
            }
            if (!aesthetic && factor && data.stream().anyMatch(Ggplot2Table::missing))
                throw new IOException("Missing categorical "+key+" values; supply an explicit category or remove those rows");
        }
        static boolean numeric(String s) {
            try {return Double.isFinite(Double.parseDouble(s));} catch (NumberFormatException ex) {return false;}
        }
        double inverse(double v){
            return switch(transform){case "log10"->Math.pow(10,v);case "log2"->Math.pow(2,v);case "log1p"->Math.expm1(v);
                case "sqrt"->v<=0?0:v*v;case "reverse"->-v;default->v;};
        }
        double tickPosition(double v){
            return switch(transform){case "log10"->Math.log10(v);case "log2"->Math.log(v)/Math.log(2);case "log1p"->Math.log1p(v);
                case "sqrt"->Math.sqrt(v);case "reverse"->-v;default->v;};
        }
        double value(String s) throws IOException {
            if (missing(s)) return Double.NaN;
            if (factor) return codes.get(s);
            if (!numeric(s)) throw new IOException("Invalid finite numeric value in "+name+": "+s);
            double v=Double.parseDouble(s);
            if (v<lo || v>hi) return Double.NaN;
            double t=switch(transform) {
                case "log10" -> Math.log10(v); case "log2" -> Math.log(v)/Math.log(2); case "log1p" -> Math.log1p(v);
                case "sqrt" -> Math.sqrt(v);case "reverse" -> -v;default -> v;
            };
            if (!Double.isFinite(t)) throw new IOException("Value outside "+transform+" domain in "+name+": "+s+"; prepare finite coordinates or use render-original");
            return t;
        }
    }

    private record Category(List<Integer> indices) implements Comparable<Category> {
        @Override public int compareTo(Category other) {
            for(int i=0;i<Math.min(indices.size(),other.indices.size());i++){
                int result=Integer.compare(indices.get(i),other.indices.get(i));if(result!=0)return result;
            }
            return Integer.compare(indices.size(),other.indices.size());
        }
    }

    private Ggplot2Table(List<Row> rows,List<String> panels,Axis x,Axis y,Axis colour,Axis fill) {
        this.rows=rows;this.panels=panels;this.x=x;this.y=y;this.colour=colour;this.fill=fill;
    }
    static Ggplot2Table read(Path file,Map<String,String> opt) throws IOException {
        String xName=FollowupSupport.required(opt,"x"),yName=opt.get("y");
        String geom=opt.get("geom");
        boolean computed=geom.equals("density") || geom.equals("bar");
        if (!computed && yName==null) throw new IOException("Supply --y");
        if (computed && yName!=null) throw new IOException("For "+geom+" supply only --x. The y axis is computed.");
        if (opt.containsKey("weight")&&!geom.equals("bar")) throw new IOException("Only bar counts accept --weight. Use --y for col.");
        List<String> keys=List.of("x","y","group","colour","fill","facet","weight","xmin","xmax","ymin","ymax");
        for(String axis:List.of("x","y")) if(opt.containsKey(axis+"min")!=opt.containsKey(axis+"max")
                || opt.containsKey(axis+"min")&&!opt.get("geom").equals("point"))throw new IOException("Interval endpoints require point and both --"+axis+"min/--"+axis+"max");
        Map<String,List<String>> cols=new HashMap<>();
        for (String key:keys) cols.put(key,new ArrayList<>());
        try (var reader=FollowupSupport.textReader(file);
             var input=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            List<String> names=input.getHeaderNames();
            if (new HashSet<>(names).size()!=names.size() || names.stream().anyMatch(String::isEmpty)) throw new IOException("Empty or duplicate TSV column");
            for(String key:keys) if(opt.containsKey(key) && !names.contains(opt.get(key))) throw new IOException("Missing --"+key+" column "+opt.get(key));
            for (var record:input) {
                if (!record.isConsistent()) throw new IOException("Wrong field count on row "+record.getRecordNumber());
                for (String key:keys) cols.get(key).add(opt.containsKey(key) ? record.get(opt.get(key)) : "");
            }
        }
        int size=cols.get("x").size();
        if(size==0) throw new IOException("The plotting table is empty");
        Axis x=new Axis("x",xName,cols.get("x"),opt,false),y=new Axis("y",yName==null?(geom.equals("bar")?"count":"density"):yName,cols.get("y"),opt,false);
        Axis colour=new Axis("colour",opt.get("colour"),cols.get("colour"),opt,true);
        Axis fill=new Axis("fill",opt.get("fill"),cols.get("fill"),opt,true);
        Axis group=new Axis("group",opt.get("group"),cols.get("group"),Map.of("group-type","factor"),true);
        var facetOptions=new HashMap<String,String>();facetOptions.put("facet-type","factor");
        if(opt.containsKey("facet-levels"))facetOptions.put("facet-levels",opt.get("facet-levels"));
        Axis facet=new Axis("facet",opt.get("facet"),cols.get("facet"),facetOptions,true);
        if ((group.name!=null && cols.get("group").stream().anyMatch(Ggplot2Table::missing))
                || (facet.name!=null && cols.get("facet").stream().anyMatch(Ggplot2Table::missing)))
            throw new IOException("Explicitly label missing group or facet categories");
        List<Category> categories=new ArrayList<>(size);
        var levels=new TreeSet<Category>();
        List<String> keysForGroups=group.name!=null ? List.of("group") : List.of("x","y","colour","fill");
        Map<String,Axis> axes=Map.of("group",group,"x",x,"y",y,"colour",colour,"fill",fill);
        for (int i=0;i<size;i++) {
            var indices=new ArrayList<Integer>();
            for (String key:keysForGroups) {
                Axis a=axes.get(key);
                if(a.name!=null && a.factor) indices.add(a.codes.getOrDefault(cols.get(key).get(i),a.levels.size()+1));
            }
            Category c=new Category(List.copyOf(indices));categories.add(c);levels.add(c);
        }
        var ids=new HashMap<Category,Integer>();int id=0;
        for(Category c:levels) ids.put(c,c.indices().isEmpty()?-1:++id);
        var rows=new ArrayList<Row>(size);
        for (int i=0;i<size;i++) {
            String col=cols.get("colour").get(i),f=cols.get("fill").get(i);
            if (colour.name!=null) colour.value(col);
            if (fill.name!=null) fill.value(f);
            String weight=cols.get("weight").get(i);
            if (!missing(weight)&&!Axis.numeric(weight)) throw new IOException("Supply finite numeric --weight values. Check data row "+(i+1));
            double w=!opt.containsKey("weight")?1:missing(weight)?Double.NaN:Double.parseDouble(weight);
            rows.add(new Row(i+1,facet.name==null?1:facet.codes.get(cols.get("facet").get(i)),ids.get(categories.get(i)),
                    x.value(cols.get("x").get(i)),y.value(cols.get("y").get(i)),col,f,
                    x.value(cols.get("xmin").get(i)),x.value(cols.get("xmax").get(i)),
                    y.value(cols.get("ymin").get(i)),y.value(cols.get("ymax").get(i)),w));
        }
        return new Ggplot2Table(rows,facet.name==null?List.of(""):facet.levels,x,y,colour,fill);
    }
}
