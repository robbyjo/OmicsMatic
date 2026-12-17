/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R001 regional allele frequencies on explicit maps world groups. */
final class VariantMapsCli {
    private VariantMapsCli() {}

    private static final String HELP = """
            variant-maps countries --rscript EXE --out NEW
            variant-maps plot --groups GROUPS.tsv --areas AREAS.tsv --rscript EXE
                              [--min-n 200] [--timeout 300] --out NEW
              Supply one variant and only aggregate data. GROUPS columns: region, variant, people, af.
              Use a fraction from 0 to 1. AREAS columns: country, region. Run countries for exact names.
              Use prepared nonoverlapping groups. No automatic ancestry assignment or pooling.
              SKIP3. Restore inputs or install R packages maps and sf in an allowed environment.
              FAIL2. Check region membership, frequencies, geometry and output paths.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = switch (args[0]) {
                case "countries" -> Set.of("rscript","timeout","out");
                case "plot" -> Set.of("groups","areas","rscript","timeout","min-n","out");
                default -> throw new IllegalArgumentException("Choose countries or plot");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("variant-maps",args[0],opts,out,err,(dir,m,w) -> {
                boolean plot = args[0].equals("plot");
                if (plot) prepare(dir,opts,m,w);
                Path script = Files.writeString(dir.resolve("render.R"),SCRIPT);
                Path log = dir.resolve("backend.log");
                int seconds = positive(opts.getOrDefault("timeout","300"),"timeout");
                int code = process(List.of(FollowupSupport.required(opts,"rscript"),"--vanilla",script.getFileName().toString()),
                        log,dir,seconds);
                if (code==3) throw new VariantScoreAnalysis.Unavailable(
                        "Install maps and sf with their dependencies in the selected R library. " + diagnostic(log));
                if (code!=0) throw new IOException("R mapping failed. " + diagnostic(log));
                if (Files.size(log)>0) w.add("R wrote diagnostics. Inspect backend.log for package or rendering warnings.");
                requireFile(dir,"versions.tsv");
                requireFile(dir,"countries.tsv");
                try (var rows = open(dir.resolve("versions.tsv"),"R","maps","sf","GDAL","GEOS")) {
                    var row = rows.iterator().next();
                    for (String name : List.of("R","maps","sf","GEOS","GDAL")) m.put(name+"_version",field(row,name));
                }
                if (plot) {
                    requireFile(dir,"regions.geojson");
                    for (String file : List.of("world.png","europe.png")) {
                        requireFile(dir,file);
                        if (ImageIO.read(dir.resolve(file).toFile())==null) throw new IOException("Cannot decode "+file);
                    }
                    Path fixes = dir.resolve("repairs.txt");
                    if (Files.exists(fixes)) w.add("sf repaired invalid source polygons for "
                            + String.join(", ",Files.readAllLines(fixes)) + ". Inspect boundaries in regions.geojson.");
                    Files.delete(dir.resolve("request.tsv"));
                }
                Files.delete(script);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See variant-maps --help.");
            return 2;
        }
    }

    private static void requireFile(Path dir,String name) throws IOException {
        Path p = dir.resolve(name);
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing R product "+name);
    }

    private static String label(String text) throws IOException {
        if (text.length()>80 || !text.equals(text.strip()) || text.indexOf('"')>=0
                || text.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use unpadded labels up to 80 characters without double quotes or control characters");
        return text;
    }

    private record Group(String variant,int people,double af) {}

    private static void prepare(Path dir,Map<String,String> opts,Map<String,Object> m,
                                List<String> warnings) throws IOException {
        Pin groups = input(opts,"groups"), areas = input(opts,"areas");
        int min = positive(opts.getOrDefault("min-n","200"),"min-n");
        var data = new LinkedHashMap<String,Group>();
        var variant = new HashSet<String>();
        try (var rows = open(groups.path(),"region","variant","people","af")) {
            for (var r : rows) {
                String name = label(field(r,"region"));
                String id = label(field(r,"variant"));
                int n = positive(field(r,"people"),"people");
                double af = number(field(r,"af"),"allele frequency");
                if (af<0 || af>1) throw new IOException("Use an allele frequency fraction between zero and one");
                variant.add(id);
                if (data.putIfAbsent(name,new Group(id,n,af))!=null)
                    throw new IOException("Repeated region at row "+r.getRecordNumber());
            }
        }
        if (variant.size()!=1) throw new IOException("Provide a nonempty table for one variant and allele");
        var members = new LinkedHashMap<String,String>();
        try (var rows = open(areas.path(),"country","region")) {
            for (var r : rows) {
                String country = label(field(r,"country")), region = label(field(r,"region"));
                if (!data.containsKey(region)) throw new IOException("No matching region for "+country);
                if (members.putIfAbsent(country,region)!=null)
                    throw new IOException("Each maps country belongs to only one region. Duplicate "+country);
            }
        }
        if (!new HashSet<>(members.values()).equals(data.keySet()))
            throw new IOException("Supply at least one country per region");
        long retained = data.values().stream().filter(g -> g.people()>=min).count();
        if (retained==0) throw new IOException("No regions meet --min-n. Check the population sizes");
        long omitted = data.size()-retained;
        if (omitted>0) warnings.add("Omitted "+omitted+(omitted==1 ? " region" : " regions")+" below --min-n "+min
                + ". Review the supplied grouping. No countries were automatically merged.");
        try (var writer = Files.newBufferedWriter(dir.resolve("request.tsv"));
             var table = output(dir,"membership.tsv","country","region","variant","people","af")) {
            writer.write("country\tregion\tvariant\tpeople\taf\tkeep\n");
            for (var entry : members.entrySet()) {
                String country = entry.getKey(), region = entry.getValue();
                Group g = data.get(region);
                boolean keep = g.people()>=min;
                writer.write(String.join("\t",country,region,g.variant(),Integer.toString(g.people()),
                        Double.toString(g.af()),keep ? "1" : "0")+"\n");
                if (keep) table.printRecord(country,region,g.variant(),g.people(),g.af());
            }
        }
        m.put("groups_sha256",groups.sha256());
        m.put("areas_sha256",areas.sha256());
        m.put("min_people",min);
        m.put("input_regions",data.size());
        m.put("mapped_regions",retained);
        groups.check();
        areas.check();
    }

    private static final String SCRIPT = """
            options(warn=1)
            missing <- c("maps","sf")[!vapply(c("maps","sf"),requireNamespace,logical(1),quietly=TRUE)]
            if(length(missing)) {
                cat("Missing packages",paste(missing,collapse=", "),"\\n")
                quit(status=3)
            }
            suppressPackageStartupMessages(library(sf))
            options(digits=16)
            write.table(data.frame(R=as.character(getRversion()),maps=as.character(packageVersion("maps")),
                                   sf=as.character(packageVersion("sf")),GEOS=sf_extSoftVersion()[["GEOS"]],
                                   GDAL=sf_extSoftVersion()[["GDAL"]]),
                        "versions.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
            raw <- maps::map("world",fill=TRUE,plot=FALSE)
            areas <- st_as_sf(raw,group=TRUE)
            stopifnot(!anyDuplicated(areas$ID),all(nzchar(areas$ID)))
            # Use GEOS on the longitude/latitude plotting plane after cutting at the antimeridian.
            w <- st_transform(areas,"OGC:CRS84")
            crosses <- vapply(st_geometry(w),function(x) st_bbox(x)[["xmax"]]>180 || st_bbox(x)[["xmin"]] < -180,logical(1))
            if (any(crosses)) st_geometry(w)[crosses] <- st_wrap_dateline(st_geometry(w)[crosses])
            stopifnot(st_bbox(w)[["xmin"]]>= -180, st_bbox(w)[["xmax"]]<=180)
            geom <- st_set_crs(st_geometry(w),NA)
            names(geom) <- w$ID
            keys <- sort(w$ID)
            write.table(data.frame(country=keys),"countries.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
            if (!file.exists("request.tsv")) quit(status=0)
            d <- read.delim("request.tsv",quote="",comment.char="",na.strings=NULL,
                            colClasses="character",encoding="UTF-8")
            unknown <- setdiff(d$country,keys)
            if (length(unknown)) stop("Unknown maps country. See variant-maps countries. First mismatch: ",unknown[1])
            d <- d[d$keep=="1",]
            regions <- unique(d$region)
            info <- d[match(regions,d$region),c("region","variant","people","af")]
            info$people <- as.integer(info$people)
            info$af <- as.double(info$af)
            groups <- lapply(regions,function(k) match(d$country[d$region==k],w$ID))
            used <- unlist(groups)
            valid <- st_is_valid(geom[used])
            if(anyNA(valid)) stop("Undetermined validity of one or more selected map geometries")
            bad <- used[!valid]
            if (length(bad)) {
                for (j in bad) {
                    fixed <- st_make_valid(geom[j])
                    if (st_geometry_type(fixed)=="GEOMETRYCOLLECTION")
                        fixed <- st_collection_extract(fixed,"POLYGON")
                    if (length(fixed)!=1 || st_is_empty(fixed) || !st_is_valid(fixed) ||
                        !st_geometry_type(fixed) %in% c("POLYGON","MULTIPOLYGON"))
                        stop("No valid polygon for ",w$ID[j])
                    geom[[j]] <- fixed[[1]]
                }
                writeLines(w$ID[bad],"repairs.txt")
            }
            union_parts <- lapply(groups,function(idx) st_union(geom[idx])[[1]])
            merged <- st_sfc(union_parts)
            stopifnot(length(merged)==nrow(info),all(st_is_valid(merged)),!any(st_is_empty(merged)),
                      all(st_geometry_type(merged) %in% c("POLYGON","MULTIPOLYGON")))
            result <- st_sf(info,geometry=st_set_crs(merged,"OGC:CRS84"))
            st_write(result,"regions.geojson",driver="GeoJSON",layer_options="COORDINATE_PRECISION=12",quiet=TRUE)
            saved <- st_read("regions.geojson",quiet=TRUE)
            stopifnot(identical(saved$region,info$region),identical(saved$variant,info$variant),
                      all(saved$people==info$people),all(abs(saved$af-info$af)<1e-14),
                      all(st_is_valid(st_set_crs(st_geometry(saved),NA))))
            # The same scale is used on both maps. A zero value is distinct from no reported data.
            pal <- grDevices::hcl.colors(256,"YlGnBu",rev=TRUE)
            top <- max(info$af)
            if (top==0) top <- 1
            cols <- pal[1+round(255*info$af/top)]
            render <- function(file,xlim,ylim,width,height,title) {
                png(file,width=width,height=height,res=160,bg="#ffffff")
                on.exit(dev.off())
                par(mar=c(5.5,1.5,4.5,1.5),xaxs="i",yaxs="i",family="sans")
                plot.new()
                plot.window(xlim=xlim,ylim=ylim,asp=1)
                rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col="#f2f7fa",border=NA)
                plot(geom,add=TRUE,col="#d2d9df",border="#ffffff",lwd=.5)
                plot(merged,add=TRUE,col=cols,border="#193954",lwd=.5)
                title(main=paste0("Allele frequency  /  ",title),adj=0,col.main="#132f45",cex.main=1.4,line=2.2)
                mtext(paste(info$variant[1], "  |  Supplied regional groups"),side=3,adj=0,line=.5,col="#364e66")
                par(xpd=NA)
                u <- par("usr")
                dx <- u[2]-u[1]
                edges <- seq(u[1],u[1]+.62*dx,length.out=257)
                h <- par("cxy")[2]
                rect(edges[-257],u[3]-1.4*h,edges[-1],u[3]-.6*h,col=pal,border=NA)
                text(u[1]+.62*dx*c(.015,.25,.5,.75,1),u[3]-2.1*h,
                     paste0(format(100*top*seq(0,1,length.out=5),digits=4,trim=TRUE),"%"),cex=.79,col="#193954")
                rect(u[1]+.70*dx,u[3]-1.4*h,u[1]+.73*dx,u[3]-.6*h,col="#d2d9df",border=NA)
                text(u[1]+.74*dx,u[3]-h,"No mapped data",adj=c(0,.5),cex=.84,col="#193954")
                mtext("Map data: Natural Earth via R maps   /   Geometry: sf",side=1,line=3.6,adj=0,cex=.75,col="#526a7d")
            }
            render("world.png",c(-180,180),c(-86,86),2400,1500,"World")
            render("europe.png",c(-27,46),c(34,73),1800,1300,"Europe")
            """;
}
