import java.awt.image.BufferedImage
import qupath.lib.scripting.QP
import qupath.lib.projects.Projects
import qupath.ext.biop.cellpose.Cellpose2D
import qupath.ext.biop.cellpose.CellposeSetup

// Run from QuPath 0.4.2 "script --image <untouched cropped DAPI2 pixels>".
// The measured ImageJ resolution has a blank unit. Supply the assumed micrometre scale explicitly.
def required = { String name -> System.getenv(name) ?: { throw new IllegalArgumentException(name) }() }
def out = new File(required('R008_OUTPUT'))
def python = required('R008_CELLPYTHON')
double diameter = required('R008_DIAMETER') as double
double scale = required('R008_UM_PER_PIXEL') as double
double expansion = required('R008_EXPANSION') as double
double limit = required('R008_CONSTRAIN') as double
if (!out.isDirectory() || new File(out, 'objects.tsv').exists())
    throw new IllegalArgumentException('A new output directory is required')
def image = QP.getCurrentImageData()
if (image == null) throw new IllegalStateException('QuPath did not load the image')
def projectDir = new File(out, 'project')
projectDir.mkdir()
def project = Projects.createProject(projectDir, BufferedImage.class)
QP.setBatchProjectAndImage(project, image)
QP.setImageType('FLUORESCENCE')
QP.setPixelSizeMicrons(scale, scale)
QP.createSelectAllObject(true)
CellposeSetup.getInstance().setCellposePytonPath(python)
def runner = Cellpose2D.builder('nuclei').channels(0).cellposeChannels(0,0)
    .diameter(diameter).pixelSize(scale).tileSize(1024).nThreads(1)
    .cellExpansion(expansion).cellConstrainScale(limit)
    .tempDirectory(new File(out, 'tiles')).modelDirectory(new File(out, 'models')).build()
runner.detectObjects(image, QP.getSelectedObjects())
def cells = image.getHierarchy().getDetectionObjects()
if (cells.isEmpty()) throw new IllegalStateException('No objects returned; inspect the genuine subprocess logs')
new File(out, 'objects.tsv').withWriter('UTF-8') { writer ->
    writer.println('x_px\ty_px\tnucleus_um2\tcell_um2\tcell_x_px\tcell_y_px')
    cells.each { cell ->
        def obj = cell.getROI()
        def nuc = cell.metaClass.respondsTo(cell, 'getNucleusROI') ? cell.getNucleusROI() : obj
        writer.println([nuc.getCentroidX(), nuc.getCentroidY(), nuc.getArea()*scale*scale,
                        obj.getArea()*scale*scale, obj.getCentroidX(), obj.getCentroidY()].join('\t'))
    }
}
new File(out, 'complete.txt').text = "objects=" + cells.size() + "\n"
