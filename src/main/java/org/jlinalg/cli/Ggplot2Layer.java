/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import static org.jlinalg.cli.Ggplot2Table.Row;

/** Numerical layer coordinates in transformed data units, before device rendering. */
final class Ggplot2Layer {
    static final double NA=Double.NaN;
    static final class Mark {
        final int panel,group,source;
        final String colour,fill;
        double x,y,xmin=NA,xmax=NA,ymin=NA,ymax=NA,lower=NA,middle=NA,upper=NA;
        double notchlower=NA,notchupper=NA,density=NA,scaled=NA,violinwidth=NA,quantile=NA,bw=NA;
        double count=NA,prop=NA,barValue=NA,barX=NA,barPoint=NA,barMultiplier=NA;
        int n,barRows;
        List<Double> outliers=List.of();
        Mark(Row row){panel=row.panel();group=row.group();source=row.index();x=row.x();y=row.y();colour=row.colour();fill=row.fill();
            xmin=row.xmin();xmax=row.xmax();ymin=row.ymin();ymax=row.ymax();}
    }
    private record Key(int panel,int group) implements Comparable<Key> {
        public int compareTo(Key other) {
            int p=Integer.compare(panel,other.panel);return p!=0?p:Integer.compare(group,other.group);
        }
    }
    static List<Mark> calculate(String geom,Ggplot2Table t,Map<String,String> options,List<String> warnings) throws IOException {
        if (Set.of("boxplot","violin").contains(geom) && (!t.x.factor || t.y.factor))
            throw new IOException("Vertical "+geom+" requires --x-type factor and a numeric --y");
        if(geom.equals("density") && t.x.factor) throw new IOException("Density needs a numeric --x");
        double coef=Double.parseDouble(options.getOrDefault("coef","1.5")),adjust=Double.parseDouble(options.getOrDefault("adjust","1"));
        if (!Double.isFinite(coef)||coef<0 || !(adjust>0)||!Double.isFinite(adjust)) throw new IOException("Use finite nonnegative --coef and positive --adjust");
        boolean old=switch(options.getOrDefault("stat-version","4.0.3")){
            case "4.0.3"->false;case "3.4.2"->true;default->throw new IOException("Choose --stat-version 4.0.3 or 3.4.2");};
        if(geom.equals("bar")||geom.equals("col")) return Ggplot2Bars.calculate(geom,t,options,warnings);
        var marks=new ArrayList<Mark>();
        var groups=new TreeMap<Key,List<Row>>();
        boolean statistic=Set.of("boxplot","violin","density").contains(geom);
        int missing=0;
        for(Row r:t.rows) {
            if (!Double.isFinite(r.x()) || (!geom.equals("density")&&!Double.isFinite(r.y()))) {
                missing++;if(statistic) continue;
            }
            if(statistic) groups.computeIfAbsent(new Key(r.panel(),r.group()),k->new ArrayList<>()).add(r);
            else marks.add(new Mark(r));
        }
        if(missing>0) warnings.add(missing+" rows have missing or censored coordinates. "
                +(statistic?"They were excluded before group statistics.":"See layer.tsv for affected coordinates and plot gaps."));
        if(!statistic){
            if(geom.equals("tile")){
                double dx=resolution(t.rows.stream().mapToDouble(Row::x).toArray()),dy=resolution(t.rows.stream().mapToDouble(Row::y).toArray());
                for(Mark m:marks){m.xmin=m.x-dx/2;m.xmax=m.x+dx/2;m.ymin=m.y-dy/2;m.ymax=m.y+dy/2;}
            }
            if(geom.equals("line")) marks.sort(Comparator.comparingInt((Mark m)->m.panel).thenComparingInt(m->m.group).thenComparingDouble(m->m.x));
            return marks;
        }
        double minX=t.rows.stream().mapToDouble(Row::x).filter(Double::isFinite).min().orElse(NA);
        double maxX=t.rows.stream().mapToDouble(Row::x).filter(Double::isFinite).max().orElse(NA);
        if(geom.equals("density") && Double.isFinite(t.x.lo)){
            minX=Math.min(t.x.value(String.valueOf(t.x.lo)),t.x.value(String.valueOf(t.x.hi)));
            maxX=Math.max(t.x.value(String.valueOf(t.x.lo)),t.x.value(String.valueOf(t.x.hi)));
        }
        Map<Integer,Double> maxDensity=new HashMap<>();
        for(var e:groups.entrySet()){
            List<Row> rows=e.getValue();Row first=rows.get(0);
            if(!geom.equals("density") && rows.stream().anyMatch(r->r.x()!=first.x()))
                throw new IOException("Group "+first.group()+" spans multiple box/violin positions. Supply a combined x/category group or omit --group.");
            if(rows.stream().anyMatch(r->!r.colour().equals(first.colour())||!r.fill().equals(first.fill())))
                throw new IOException("Colour or fill varies within a computed group. Map constant group-level aesthetics or use render-original.");
            double[] values=rows.stream().mapToDouble(geom.equals("density")?Row::x:Row::y).toArray();
            if(geom.equals("boxplot")) {marks.add(box(first,values,coef));continue;}
            if(values.length<2){warnings.add("Group "+first.group()+" in panel "+first.panel()+" has fewer than two observations and no density.");continue;}
            double low=geom.equals("violin")?Arrays.stream(values).min().orElseThrow():minX;
            double high=geom.equals("violin")?Arrays.stream(values).max().orElseThrow():maxX;
            if(!(low<high)) throw new IOException("Density grid for group "+first.group()+" has one distinct coordinate. Use render-original to inspect release-specific collapsed-grid behavior.");
            var grid=Ggplot2Density.calculate(values,low,high,adjust,old);
            double maximum=Arrays.stream(grid.density()).max().orElseThrow();
            maxDensity.merge(first.panel(),maximum,Math::max);
            double[] qs=geom.equals("violin")&&!old?new double[]{Ggplot2Density.quantile(values,.25),Ggplot2Density.quantile(values,.5),Ggplot2Density.quantile(values,.75)}:new double[0];
            for (int i=0;i<grid.x().length;i++) {
                double value=grid.x()[i];
                if(Arrays.stream(qs).anyMatch(q->q==value))continue;
                marks.add(densityMark(first,geom,grid,value,grid.density()[i],maximum,values.length));
            }
            for(int i=0;i<qs.length;i++) {
                var mark=densityMark(first,geom,grid,qs[i],Ggplot2Density.interpolate(grid,qs[i]),maximum,values.length);
                mark.quantile=(i+1)*.25;marks.add(mark);
            }
        }
        if(geom.equals("boxplot")||geom.equals("violin")) {
            boolean box=geom.equals("boxplot");
            var positions=new TreeMap<Integer,Map<Double,SortedSet<Integer>>>();
            for(Mark m:marks) positions.computeIfAbsent(m.panel,k->new TreeMap<>()).computeIfAbsent(m.x,k->new TreeSet<>()).add(m.group);
            for(Mark m:marks){
                var categories=positions.get(m.panel);var sharing=categories.get(m.x);
                double width=(box?.75:.9)/sharing.size();
                int index=sharing.headSet(m.group).size();
                m.x+=width*(index+.5-sharing.size()/2.0);
                if(box&&categories.values().stream().anyMatch(g->g.size()>1))width*=.9;
                m.xmin=m.x-width/2;m.xmax=m.x+width/2;
                if(!box)m.violinwidth=m.density/maxDensity.get(m.panel);
            }
            marks.sort(Comparator.comparingInt((Mark m)->m.panel).thenComparingDouble(m->m.x));
        }
        return marks;
    }
    private static Mark box(Row row,double[] values,double coef) {
        var m=new Mark(row);m.n=values.length;m.y=NA;
        m.lower=Ggplot2Density.quantile(values,.25);m.middle=Ggplot2Density.quantile(values,.5);m.upper=Ggplot2Density.quantile(values,.75);
        double iqr=m.upper-m.lower,low=m.lower-coef*iqr,high=m.upper+coef*iqr;
        m.ymin=m.lower;m.ymax=m.upper;var outliers=new ArrayList<Double>();
        for(double y:values)if(y<low||y>high)outliers.add(y);else{m.ymin=Math.min(m.ymin,y);m.ymax=Math.max(m.ymax,y);}
        m.outliers=List.copyOf(outliers);
        m.notchlower=m.middle-1.58*iqr/Math.sqrt(m.n);m.notchupper=m.middle+1.58*iqr/Math.sqrt(m.n);
        return m;
    }
    private static Mark densityMark(Row row,String geom,Ggplot2Density.Grid grid,double coordinate,double density,double maximum,int n) {
        var m=new Mark(row);m.n=n;m.bw=grid.bandwidth();m.density=density;m.scaled=density/maximum;
        if(geom.equals("violin"))m.y=coordinate;else{m.x=coordinate;m.y=density;}
        return m;
    }
    private static double resolution(double[] values) {
        double[] unique=Arrays.stream(values).filter(Double::isFinite).sorted().distinct().toArray();
        if (unique.length<2)return 1;
        double min=Double.POSITIVE_INFINITY;
        for(int i=1;i<unique.length;i++) min=Math.min(min,unique[i]-unique[i-1]);
        return min;
    }
}
