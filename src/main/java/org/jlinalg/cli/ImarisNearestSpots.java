/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class ImarisNearestSpots {
    private ImarisNearestSpots() {}

    static final Set<String> OPTIONS = Set.of("spots","sets","reference","out");
    static final String HELP = """
            imaris nearest-spots (--spots SPOTS.tsv[.gz] | --sets SETS.tsv) --reference GROUP --out NEW
              SPOTS requires image, time, group, id, x, y, z (coordinates in micrometres).
              SETS requires image, group, file. Each file is an Imaris Position CSV export.
              Searches within each image and time, excluding each spot itself. Writes nearest.tsv.
            """;

    record Frame(String image, String time) {}
    record Spot(Frame frame, String group, String id, double x, double y, double z, int order) {
        double coordinate(int axis) {
            return switch (axis) { case 0 -> x; case 1 -> y; default -> z; };
        }
    }
    private record Node(Spot point, int axis, Node left, Node right) {}

    private static Node build(Spot[] points, int start, int end, int depth) {
        if (start == end) return null;
        int axis = depth % 3;
        Arrays.sort(points, start, end, Comparator.comparingDouble((Spot p) -> p.coordinate(axis)).thenComparingInt(Spot::order));
        int middle = start + (end-start)/2;
        return new Node(points[middle],axis,build(points,start,middle,depth+1),build(points,middle+1,end,depth+1));
    }

    static final class Index {
        private final Node root;

        Index(List<Spot> spots) {
            Spot[] points = spots.toArray(Spot[]::new);
            root = build(points,0,points.length,0);
        }

        Match nearest(Spot query) {
            Match match = new Match();
            match.search(query,root);
            return match;
        }
    }

    static final class Match {
        Spot point;
        double distance = Double.POSITIVE_INFINITY;
        void search(Spot query, Node node) {
            if (node == null) return;
            Spot other = node.point;
            if (query.order != other.order) {
                double d = Math.hypot(Math.hypot(query.x-other.x,query.y-other.y),query.z-other.z);
                if (point == null || d < distance || (d == distance && other.order < point.order)) {
                    point = other;
                    distance = d;
                }
            }
            double offset = query.coordinate(node.axis)-other.coordinate(node.axis);
            Node near = offset <= 0 ? node.left : node.right;
            Node far = offset <= 0 ? node.right : node.left;
            search(query,near);
            if (Math.abs(offset) <= distance) search(query,far);
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String ref = FollowupSupport.required(options,"reference");
        var spots = ImarisSpotTables.read(options,manifest);
        var references = new HashMap<Frame,List<Spot>>();
        for (Spot p : spots) {
            if (p.group.equals(ref)) references.computeIfAbsent(p.frame, f -> new ArrayList<>()).add(p);
        }
        if (references.isEmpty()) throw new IOException("No spots have the requested reference group " + ref);
        var indexes = new HashMap<Frame,Index>();
        for (var entry : references.entrySet())
            indexes.put(entry.getKey(), new Index(entry.getValue()));

        int unavailable = 0;
        try (var table = VariantScoreAnalysis.output(dir,"nearest.tsv","image","time","group","id","reference_group","nearest_id","distance_um","status")) {
            for (Spot query : spots) {
                Index index = indexes.get(query.frame);
                Match match = index == null ? new Match() : index.nearest(query);
                if (match.point == null) {
                    unavailable++;
                    table.printRecord(query.frame.image,query.frame.time,query.group,query.id,ref,"","NA","no-eligible-reference");
                } else {
                    if (!Double.isFinite(match.distance)) throw new IOException("Distance exceeds numeric range at spot " + query.id);
                    table.printRecord(query.frame.image,query.frame.time,query.group,query.id,ref,match.point.id,match.distance,"measured");
                }
            }
        }
        if (unavailable > 0) warnings.add(unavailable+" spots have no eligible reference in their image and time. Check the reference group and frame identifiers.");
        manifest.put("reference_group",ref);
        manifest.put("input_spots",spots.size());
        manifest.put("reference_spots",references.values().stream().mapToInt(List::size).sum());
        manifest.put("unmatched_spots",unavailable);
        manifest.put("metric","3D centre-to-centre Euclidean distance in micrometres; excludes self, ties follow input order");
    }
}
