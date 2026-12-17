/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R021 molecule assignment on prepared 2D cell polygons and decoded RNA points. */
final class StrtreeCli {
    private StrtreeCli() {}

    private static final String HELP = """
            strtree assign --cells VERTICES.tsv --molecules POINTS.tsv
                           [--predicate within|covered_by] --out NEW
              Cells require section, cell, ring, x, y. Ring 0 is exterior, 1 and up are holes.
              Molecules require section, molecule, gene, x, y in the same coordinate system.
              Default within excludes boundaries. covered_by includes boundaries.
              Count unique hits only. Retain cells with more than four assigned molecules.
              SKIP3. Restore missing input files. FAIL2. Check IDs, coordinates and ring topology.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("assign")) throw new IllegalArgumentException("Choose assign");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("cells","molecules","predicate","out"));
            return VariantScoreAnalysis.execute("strtree","assign",opts,out,err,(dir,m,w) -> {
                Pin cells = input(opts,"cells"), molecules = input(opts,"molecules");
                String predicate = opts.getOrDefault("predicate","within");
                boolean closed = switch (predicate) {
                    case "within" -> false;
                    case "covered_by" -> true;
                    default -> throw new IOException("Choose within or covered_by");
                };
                var polygons = polygons(cells.path());
                m.put("cells_sha256",cells.sha256());
                m.put("molecules_sha256",molecules.sha256());
                m.put("predicate",predicate);
                m.put("minimum_assigned",5);
                m.put("cells",polygons.size());
                assign(polygons,molecules.path(),closed,dir,m,w);
                cells.check();
                molecules.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See strtree --help.");
            return 2;
        }
    }

    private record Id(String section, String name) {}
    private record Point(double x, double y) {
        boolean same(Point b) { return x==b.x && y==b.y; }
        boolean onSegmentBounds(Point a, Point b) {
            return Math.min(a.x,b.x) <= x && x <= Math.max(a.x,b.x)
                    && Math.min(a.y,b.y) <= y && y <= Math.max(a.y,b.y);
        }
    }

    private enum Location { OUTSIDE, BOUNDARY, INSIDE }

    // Evaluate the sign exactly for nearly collinear binary64 points, including
    // coordinate products too small or large to settle the test in double.
    private static int orient(Point a, Point b, Point p) {
        double l = (b.x-a.x)*(p.y-a.y), r = (b.y-a.y)*(p.x-a.x);
        double bound = Math.abs(l)+Math.abs(r);
        if (bound >= Double.MIN_NORMAL && Math.abs(l-r) > bound*1e-14)
            return l > r ? 1 : -1;
        if ((b.x==a.x && p.x==a.x) || (b.y==a.y && p.y==a.y)) return 0;
        BigDecimal ax = new BigDecimal(a.x), ay = new BigDecimal(a.y);
        return new BigDecimal(b.x).subtract(ax).multiply(new BigDecimal(p.y).subtract(ay))
                .compareTo(new BigDecimal(b.y).subtract(ay).multiply(new BigDecimal(p.x).subtract(ax)));
    }

    private static boolean cross(Point a, Point b, Point c, Point d) {
        if (Math.max(a.x,b.x)<Math.min(c.x,d.x) || Math.max(c.x,d.x)<Math.min(a.x,b.x)
                || Math.max(a.y,b.y)<Math.min(c.y,d.y) || Math.max(c.y,d.y)<Math.min(a.y,b.y)) return false;
        return orient(a,b,c)*orient(a,b,d)<=0 && orient(c,d,a)*orient(c,d,b)<=0;
    }

    private static final class Ring {
        final Point[] points;
        Ring(List<Point> vertices, String label) throws IOException {
            int n = vertices.size();
            if (n > 1 && vertices.get(0).same(vertices.get(n-1))) n--;
            if (n < 3) throw new IOException("Need three distinct vertices in " + label);
            points = vertices.subList(0,n).toArray(Point[]::new);
            for (int i=0; i<n; i++) {
                Point a = points[i], b = points[(i+1)%n], c = points[(i+2)%n];
                if (a.same(b) || (orient(a,b,c)==0 && !b.onSegmentBounds(a,c)))
                    throw new IOException("Zero-length or retraced side in " + label);
                for (int j=i+2; j<n; j++) {
                    if (i==0 && j==n-1) continue;
                    if (cross(a,b,points[j],points[(j+1)%n]))
                        throw new IOException("Self-intersection in " + label);
                }
            }
        }

        boolean intersects(Ring other) {
            for (int i=0; i<points.length; i++) {
                for (int j=0; j<other.points.length; j++) {
                    if (cross(points[i],points[(i+1)%points.length],
                            other.points[j],other.points[(j+1)%other.points.length])) return true;
                }
            }
            return false;
        }

        Location locate(Point p) {
            boolean inside = false;
            Point a = points[points.length-1];
            for (Point b : points) {
                if (p.y>=Math.min(a.y,b.y) && p.y<=Math.max(a.y,b.y)) {
                    int direction = orient(a,b,p);
                    if (direction==0 && p.onSegmentBounds(a,b)) return Location.BOUNDARY;
                    if ((a.y>p.y)!=(b.y>p.y) && (direction>0)==(b.y>a.y)) inside = !inside;
                }
                a = b;
            }
            return inside ? Location.INSIDE : Location.OUTSIDE;
        }
    }

    private static final class Cell {
        final Id id;
        final int ordinal;
        final Ring exterior;
        final List<Ring> holes = new ArrayList<>();
        final Map<String,Long> counts = new TreeMap<>();
        long total;

        Cell(Id id, int ordinal, Map<Integer,List<Point>> rings) throws IOException {
            this.id = id;
            this.ordinal = ordinal;
            String label = "cell " + id.name + " of section " + id.section;
            if (!rings.containsKey(0)) throw new IOException("Missing ring 0 for " + label);
            exterior = new Ring(rings.get(0),label);
            for (var e : rings.entrySet()) {
                if (e.getKey()==0) continue;
                Ring hole = new Ring(e.getValue(),label + " hole " + e.getKey());
                if (exterior.locate(hole.points[0])!=Location.INSIDE || exterior.intersects(hole))
                    throw new IOException("Hole outside or touching the exterior for " + label);
                for (Ring prior : holes) {
                    if (prior.intersects(hole) || hole.locate(prior.points[0])!=Location.OUTSIDE
                            || prior.locate(hole.points[0])!=Location.OUTSIDE)
                        throw new IOException("Intersecting or nested holes for " + label);
                }
                holes.add(hole);
            }
        }

        Location locate(Point p) {
            Location where = exterior.locate(p);
            if (where!=Location.INSIDE) return where;
            for (Ring hole : holes) {
                Location h = hole.locate(p);
                if (h==Location.BOUNDARY) return h;
                if (h==Location.INSIDE) return Location.OUTSIDE;
            }
            return Location.INSIDE;
        }
    }

    private static List<Cell> polygons(Path input) throws IOException {
        var grouped = new LinkedHashMap<Id,Map<Integer,List<Point>>>();
        try (var rows = open(input,"section","cell","ring","x","y")) {
            for (var row : rows) {
                Id id = new Id(field(row,"section"),field(row,"cell"));
                int k = Integer.parseInt(field(row,"ring"));
                if (k<0) throw new IOException("Use nonnegative ring numbers");
                var vertices = grouped.computeIfAbsent(id,d -> new HashMap<>())
                        .computeIfAbsent(k,r -> new ArrayList<>());
                vertices.add(new Point(number(field(row,"x"),"x"),number(field(row,"y"),"y")));
            }
        }
        if (grouped.isEmpty()) throw new IOException("Supply cell vertices");
        var cells = new ArrayList<Cell>();
        for (var e : grouped.entrySet()) cells.add(new Cell(e.getKey(),cells.size(),e.getValue()));
        return cells;
    }

    private record Hit(Cell cell, Location where) {}

    /** Bulk-load successive levels using sort-tile-recursive packing, ten children per box. */
    private static final class Box {
        private static final int CAPACITY = 10;
        final Cell cell;
        final Box[] children;
        double left = Double.POSITIVE_INFINITY, bottom = left;
        double right = Double.NEGATIVE_INFINITY, top = right;

        Box(Cell cell) {
            this.cell = cell;
            children = null;
            for (Point p : cell.exterior.points) expand(p.x,p.y);
        }

        Box(List<Box> boxes) {
            cell = null;
            children = boxes.toArray(Box[]::new);
            for (Box child : children) {
                expand(child.left,child.bottom);
                expand(child.right,child.top);
            }
        }

        void expand(double x, double y) {
            left = Math.min(left,x);
            right = Math.max(right,x);
            bottom = Math.min(bottom,y);
            top = Math.max(top,y);
        }

        static Box pack(List<Box> level) {
            while (level.size()>1) {
                int groups = 1+(level.size()-1)/CAPACITY;
                int slices = (int)Math.ceil(Math.sqrt(groups));
                int width = 1+(level.size()-1)/slices;
                level.sort(Comparator.comparingDouble(b -> b.left*.5+b.right*.5));
                List<Box> parents = new ArrayList<>(groups);
                for (int start=0; start<level.size(); start+=width) {
                    int stop = Math.min(level.size(),start+width);
                    level.subList(start,stop).sort(Comparator.comparingDouble(b -> b.bottom*.5+b.top*.5));
                    for (int j=start; j<stop; j+=CAPACITY)
                        parents.add(new Box(level.subList(j,Math.min(stop,j+CAPACITY))));
                }
                level = parents;
            }
            return level.get(0);
        }

        void query(Point p, List<Hit> hits) {
            if (p.x<left || p.x>right || p.y<bottom || p.y>top) return;
            if (cell != null) {
                Location where = cell.locate(p);
                if (where!=Location.OUTSIDE) hits.add(new Hit(cell,where));
            } else {
                for (Box child : children) child.query(p,hits);
            }
        }
    }

    private static void assign(List<Cell> cells, Path molecules, boolean closed, Path dir,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        var sections = new HashMap<String,List<Box>>();
        for (Cell c : cells) sections.computeIfAbsent(c.id.section,s -> new ArrayList<>()).add(new Box(c));
        var index = new HashMap<String,Box>();
        sections.forEach((section,boxes) -> index.put(section,Box.pack(boxes)));
        var ids = new HashSet<Id>();
        var hits = new ArrayList<Hit>();
        long unique = 0, ambiguous = 0, outside = 0, excluded = 0;
        try (var rows = open(molecules,"section","molecule","gene","x","y");
             var details = output(dir,"hits.tsv","section","molecule","cell","location","matches_predicate");
             var table = output(dir,"assignments.tsv","section","molecule","gene","matches","status","cell")) {
            for (var row : rows) {
                Id id = new Id(field(row,"section"),field(row,"molecule"));
                if (!ids.add(id)) throw new IOException("Repeated molecule ID " + id.name + " in " + id.section);
                String gene = field(row,"gene");
                Box root = index.get(id.section);
                if (root==null) throw new IOException("No polygons for molecule section " + id.section);
                Point point = new Point(number(field(row,"x"),"x"),number(field(row,"y"),"y"));
                hits.clear();
                root.query(point,hits);
                hits.sort(Comparator.comparingInt(h -> h.cell.ordinal));
                Cell owner = null;
                int matches = 0;
                for (Hit hit : hits) {
                    boolean match = closed || hit.where==Location.INSIDE;
                    details.printRecord(id.section,id.name,hit.cell.id.name,
                            hit.where.name().toLowerCase(Locale.ROOT),match);
                    if (match) {
                        owner = hit.cell;
                        matches++;
                    }
                }
                String status;
                if (matches==1) {
                    unique++;
                    status = "assigned";
                    owner.total++;
                    owner.counts.merge(gene,1L,Long::sum);
                } else if (matches>1) {
                    ambiguous++;
                    status = "ambiguous";
                } else if (hits.isEmpty()) {
                    outside++;
                    status = "outside";
                } else {
                    excluded++;
                    status = "boundary_excluded";
                }
                table.printRecord(id.section,id.name,gene,matches,status,matches==1 ? owner.id.name : "");
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply decoded molecules");
        long retained = 0;
        try (var totals = output(dir,"cells.tsv","section","cell","assigned","retained");
             var counts = output(dir,"counts.tsv","section","cell","gene","count")) {
            for (Cell cell : cells) {
                totals.printRecord(cell.id.section,cell.id.name,cell.total,cell.total>4);
                if (cell.total<=4) continue;
                retained++;
                for (var e : cell.counts.entrySet())
                    counts.printRecord(cell.id.section,cell.id.name,e.getKey(),e.getValue());
            }
        }
        manifest.put("molecules",ids.size());
        manifest.put("assigned",unique);
        manifest.put("ambiguous",ambiguous);
        manifest.put("outside",outside);
        manifest.put("boundary_excluded",excluded);
        manifest.put("retained_cells",retained);
        if (ambiguous+outside+excluded>0)
            warnings.add("Omitted molecules from counts. Ambiguous " + ambiguous + ", outside " + outside
                    + ", boundary only " + excluded + ". Review hits.tsv, coordinates and predicate.");
        if (retained==0)
            warnings.add("No cell had more than four uniquely assigned molecules. Review cells.tsv and the input alignment.");
    }
}
