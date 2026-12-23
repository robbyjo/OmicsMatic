/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.Ggplot2Layer.Mark;

/** Native Cartesian ggplot2 subset with inspectable statistical layer coordinates. */
final class Ggplot2Native {
    static final String HELP="""
            ggplot2 render --input TSV --geom point|line|step|tile|boxplot|violin|density|bar|col
              --x COLUMN [--y COLUMN] [--group COLUMN] [--colour COLUMN] [--fill COLUMN]
              [--facet COLUMN] [--facet-levels A,B,...] [--x-type auto|numeric|factor] [--x-levels A,B,...]
              [--x-transform identity|log10|log2|log1p|sqrt|reverse] [--x-limits min,max]
              [--xmin COLUMN --xmax COLUMN] [--ymin COLUMN --ymax COLUMN]
              [--width 960 --height 640] [--stat-version 4.0.3|3.4.2] --out NEW
            The y axis supports the same type, levels, limits and transforms as x.
            For colour/fill use --colour-type, --fill-type, --colour-levels or --fill-levels.
            For a numeric fill palette supply --fill-low/--fill-high. For a categorical palette use
            --fill-values/--colour-values with factor levels. Tiles accept --tile-border.
            For boxplots choose --coef (default 1.5). For density/violin choose --adjust (default 1).
            Point intervals use optional uncapped horizontal/vertical segments. Numeric limits act before statistics.
            For bar supply --x and optional --weight COLUMN. For col supply --x and numeric --y.
              [--position stack|fill|identity|dodge] [--reverse-stack true|false] [--bar-width NUMBER]
              [--bar-labels true|false] [--x-order appearance] [--fill-label TEXT]
              [--total-points true --total-label TEXT --total-colour #EE0000 --total-headroom 1.1 --total-breaks 0,300,600]
            Bars use identity scales. Total points require fill positioning and nonnegative heights.
            Read bars.tsv and the optional layer-2.tsv for totals. See ggplot2/BARS.md.
            Read layer.tsv, outliers.tsv, panels.tsv, figure.png and any WARNINGS.md. See ggplot2/NATIVE.md.
            """;
    private static final Set<String> GEOMS=Set.of("point","line","step","tile","boxplot","violin","density","bar","col");
    private static final Set<String> BAR_OPTIONS=Set.of("weight","position","bar-width","reverse-stack",
            "total-points","total-label","total-colour","total-headroom","total-breaks","bar-labels","fill-label");
    private static final Set<String> OPTIONS=new HashSet<>(Set.of("x-order","input","geom","x","y","group","colour","fill","facet","out",
            "x-type","y-type","colour-type","fill-type","facet-levels","x-levels","y-levels","colour-levels","fill-levels",
            "x-transform","y-transform","x-limits","y-limits","xmin","xmax","ymin","ymax",
            "coef","adjust","stat-version","width","height","format","title","x-label","y-label",
            "fill-values","colour-values","fill-low","fill-high","tile-border"));
    static { OPTIONS.addAll(BAR_OPTIONS); }
    private Ggplot2Native(){}
    static int run(String[] args,PrintStream out,PrintStream err){
        if(args.length==0 || args.length==1&&Set.of("help","--help","-h").contains(args[0])){out.print(HELP);return 0;}
        try{
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ggplot2","render",o,out,err,(dir,manifest,warnings)->{
                String geom=FollowupSupport.required(o,"geom");Path input=Path.of(FollowupSupport.required(o,"input"));
                if(!GEOMS.contains(geom))throw new IOException("Unsupported native geometry "+geom+". Choose a listed geometry or use render-original");
                boolean bars=geom.equals("bar")||geom.equals("col");
                if(!bars&&!Collections.disjoint(BAR_OPTIONS,o.keySet()))throw new IOException("Bar options require --geom bar or col");
                if(!o.getOrDefault("format","png").equals("png"))throw new IOException("Use --format png for native graphics; render-original also supports PDF");
                if(geom.equals("density")&&(o.containsKey("y-limits")||o.containsKey("y-transform")))
                    throw new IOException("Density computes y after the x statistic; use render-original for y-scale transformation or censoring");
                if(o.containsKey("coef")&&!geom.equals("boxplot") || o.containsKey("adjust")&&!Set.of("density","violin").contains(geom))
                    throw new IOException("Use --coef only with boxplot and --adjust only with density or violin");
                int width=Integer.parseInt(o.getOrDefault("width","960")),height=Integer.parseInt(o.getOrDefault("height","640"));
                if(width<150||height<150||(long)width*height>36000000L)throw new IOException("Use dimensions of at least 150 pixels and at most 36 million pixels total");
                String hash=FollowupSupport.hash(input);
                var table=Ggplot2Table.read(input,o);var marks=Ggplot2Layer.calculate(geom,table,o,warnings);
                if(!FollowupSupport.hash(input).equals(hash))throw new IOException("Input changed while reading");
                if(o.containsKey("tile-border")&&(!geom.equals("tile")||table.colour.name!=null))throw new IOException("Fixed tile border requires a tile without mapped colour");
                if((o.containsKey("fill-low")||o.containsKey("fill-high"))&&(table.fill.factor||table.fill.name==null))
                    throw new IOException("A fill gradient requires a numeric fill mapping");
                var colour=new Ggplot2Figure.Colours(table.colour,marks,false,o);
                var fill=new Ggplot2Figure.Colours(table.fill,marks,true,o);
                if(bars){
                    FollowupSupport.bool(o,"bar-labels",false);
                    if(o.containsKey("fill-label")&&!o.containsKey("fill")) throw new IOException("Supply --fill for --fill-label");
                    totals(dir,o,table,marks);
                    Ggplot2BarFigure.render(dir.resolve("figure.png"),geom,table,marks,width,height,o,colour,fill,warnings);
                    try(var data=VariantScoreAnalysis.output(dir,"bars.tsv","PANEL","group","x_level","original_x","input_value",
                                "bar_rows","input_row","count","prop","x","xmin","xmax","y","ymin","ymax","fill_value","fill","colour")){
                        for(Mark m:marks)data.printRecord(m.panel,m.group,xLabel(table,m),number(m.barX),number(m.barValue),
                            m.barRows,geom.equals("col")?m.source:"NA",number(m.count),number(m.prop),number(m.x),number(m.xmin),
                            number(m.xmax),number(m.y),number(m.ymin),number(m.ymax),m.fill,hex(fill.get(m.fill,java.awt.Color.DARK_GRAY)),
                            hex(colour.get(m.colour,null)));
                    }
                    manifest.put("position",o.getOrDefault("position","stack"));
                    manifest.put("total_points",marks.stream().filter(m->Double.isFinite(m.barPoint)).count());
                }else Ggplot2Figure.render(dir.resolve("figure.png"),geom,table,marks,width,height,o,colour,fill);
                write(dir,marks,table,o,colour,fill);
                if(marks.isEmpty())warnings.add("No layer rows could be computed. Check mapped columns, group sizes, missing observations and scale limits.");
                manifest.put("input_sha256",hash);manifest.put("engine","native-java");manifest.put("geometry",geom);
                manifest.put("stat_version",o.getOrDefault("stat-version","4.0.3"));manifest.put("input_rows",table.rows.size());
                manifest.put("layer_rows",marks.size());manifest.put("panels",table.panels);
                manifest.put("x_levels",table.x.levels);manifest.put("y_levels",table.y.levels);
                manifest.put("settings",new TreeMap<>(o));manifest.put("raster_pixels",List.of(width,height));
            });
        }catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See ggplot2 render --help.");return 2;}
    }
    private record Bin(int panel,double x) implements Comparable<Bin>{
        public int compareTo(Bin b){
            int c=Integer.compare(panel,b.panel);
            return c==0?Double.compare(x,b.x):c;
        }
    }
    private static String xLabel(Ggplot2Table t,Mark m){
        return t.x.factor?t.x.levels.get((int)m.barX-1):number(m.barX);
    }
    private static void totals(Path dir,Map<String,String> o,Ggplot2Table t,List<Mark> marks)throws IOException{
        if(!FollowupSupport.bool(o,"total-points",false)){
            if(o.keySet().stream().anyMatch(k->k.startsWith("total-")&&!k.equals("total-points")))
                throw new IOException("Supply --total-points true to configure a second axis");
            return;
        }
        if(!"fill".equals(o.get("position")))throw new IOException("Total points require --position fill");
        double headroom=Double.parseDouble(o.getOrDefault("total-headroom","1.1"));
        if(!Double.isFinite(headroom)||headroom<1)throw new IOException("Supply finite --total-headroom of at least 1");
        String colour=hex(Ggplot2Figure.colour(o.getOrDefault("total-colour","#EE0000")));
        var first=new TreeMap<Bin,Mark>();
        var values=new HashMap<Bin,Double>();
        for(Mark m:marks){
            if(m.barValue<0 || !Double.isFinite(m.y))throw new IOException("Total points require nonnegative heights and finite stack coordinates");
            var bin=new Bin(m.panel,m.barX);
            first.putIfAbsent(bin,m);
            values.merge(bin,m.barValue,Double::sum);
        }
        double multiplier=Collections.max(values.values())*headroom;
        if(!(multiplier>0)||!Double.isFinite(multiplier))throw new IOException("Supply a positive maximum total and a finite secondary scale");
        if(o.containsKey("total-breaks")){
            double last=-1;
            for(String token:o.get("total-breaks").split(",",-1)){
                double tick=Double.parseDouble(token);
                if(!Double.isFinite(tick)||tick<=last||tick<0||tick>multiplier)
                    throw new IOException("Use increasing --total-breaks between 0 and "+multiplier);
                last=tick;
            }
        }
        try(var points=VariantScoreAnalysis.output(dir,"layer-2.tsv","PANEL","group","x","y","total","multiplier","colour","x_level")){
            for(var e:first.entrySet()){
                Mark m=e.getValue();
                double total=values.get(e.getKey());
                m.barMultiplier=multiplier;
                m.barPoint=total/multiplier;
                points.printRecord(m.panel,t.x.factor?(int)m.barX:-1,number(m.barX),number(m.barPoint),
                                   number(total),number(multiplier),colour,xLabel(t,m));
            }
        }
    }
    private static String number(double d){return Double.isFinite(d)?Double.toString(d):"NA";}
    private static String hex(java.awt.Color colour){return colour==null?"NA":String.format(Locale.ROOT,"#%06X",colour.getRGB()&0xFFFFFF);}
    private static void write(Path dir,List<Mark> marks,Ggplot2Table table,Map<String,String> opt,
            Ggplot2Figure.Colours colour,Ggplot2Figure.Colours fill)throws IOException{
        try(var layers=VariantScoreAnalysis.output(dir,"layer.tsv","PANEL","group","x","y","xmin","xmax","ymin","ymax",
                "lower","middle","upper","notchlower","notchupper","outliers","density","scaled","ndensity","count","n",
                "violinwidth","quantile","bandwidth","input_row","colour_value","fill_value","colour","fill");
            var outliers=VariantScoreAnalysis.output(dir,"outliers.tsv","layer_row","outlier_index","value");
            var panels=VariantScoreAnalysis.output(dir,"panels.tsv","PANEL","ROW","COL","facet")){
            int n=table.panels.size(),cols=n<=3?n:(int)Math.ceil(Math.sqrt(n));
            for(int i=0;i<n;i++)panels.printRecord(i+1,i/cols+1,i%cols+1,table.panels.get(i));
            int i=0;
            for(Mark m:marks){
                i++;var values=new StringJoiner(",");int j=0;
                for(double out:m.outliers){values.add(number(out));outliers.printRecord(i,++j,number(out));}
                layers.printRecord(m.panel,m.group,number(m.x),number(m.y),number(m.xmin),number(m.xmax),number(m.ymin),
                    number(m.ymax),number(m.lower),number(m.middle),number(m.upper),number(m.notchlower),number(m.notchupper),
                    values.toString(),number(m.density),number(m.scaled),number(m.scaled),number("bar".equals(opt.get("geom"))?m.count:m.density*m.n),m.n==0?"NA":m.n,
                    number(m.violinwidth),number(m.quantile),number(m.bw),m.n==0&&!"bar".equals(opt.get("geom"))?m.source:"NA",m.colour,m.fill,
                    opt.containsKey("tile-border")?hex(Ggplot2Figure.colour(opt.get("tile-border"))):hex(colour.get(m.colour,null)),hex(fill.get(m.fill,m.barRows>0?java.awt.Color.DARK_GRAY:null)));
            }
        }
        int index=1;
        for(String axis:List.of("x","y"))if(opt.containsKey(axis+"min")){
            try(var out=VariantScoreAnalysis.output(dir,"layer-"+(++index)+".tsv","PANEL","group","x","y","xend","yend","input_row")){
                for(Mark m:marks){
                    if(axis.equals("x"))out.printRecord(m.panel,m.group,number(m.xmin),number(m.y),number(m.xmax),number(m.y),m.source);
                    else out.printRecord(m.panel,m.group,number(m.x),number(m.ymin),number(m.x),number(m.ymax),m.source);
                }
            }
        }
    }
}
