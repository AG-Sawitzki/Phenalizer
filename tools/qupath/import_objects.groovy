/**
 * Import computed annotations (e.g. the background mask from tools/background_mask.py) into the images of a
 * QuPath project (QuPath 0.7.0), replacing earlier imports of the same class only.
 *
 * For each image, <OBJECTS_DIR>/<unique_region>.<SUFFIX>.geojson is read (GeoJSON FeatureCollection; class from
 * each feature's "classification"). Annotations of those classes already in the image are removed first, so
 * running it again replaces the old mask; every other annotation (the hand-drawn ones) is left as it is.
 * Images without a file are skipped. The classes are added to the project's class list if missing.
 * Close the project in QuPath before running this from the command line.
 *
 * Edit the imported areas like any annotation (brush with Alt to subtract, etc.); export_annotations.groovy
 * exports them with the rest. Running this script again overwrites those edits for that class.
 *
 * GUI: open the project, Automate > Script editor, set OBJECTS_DIR below, Run.
 * Command line:
 *   "QuPath-0.7.0 (console).exe" script import_objects.groovy -a "<project.qpproj>" -a "<objects dir>" [-a background]
 */
import java.awt.image.BufferedImage
import qupath.lib.io.PathIO
import qupath.lib.objects.classes.PathClass
import qupath.lib.projects.ProjectIO

// ------------------------------------------------------------------ settings
String OBJECTS_DIR = ''   // folder with <unique_region>.<SUFFIX>.geojson (forward slashes)
String SUFFIX = 'background'
// ------------------------------------------------------------------

def a = binding.hasVariable('args') ? (args as List) : []
def project = a ? ProjectIO.loadProject(new File(a[0]), BufferedImage) : getProject()
if (a.size() >= 2 && a[1]) OBJECTS_DIR = a[1]
if (a.size() >= 3 && a[2]) SUFFIX = a[2]
if (project == null)
    throw new IllegalStateException('Open a project first (or pass the .qpproj path with -a)')
def dir = new File(OBJECTS_DIR)
if (!dir.isDirectory())
    throw new IllegalArgumentException("Not a folder: ${dir} (set OBJECTS_DIR or pass it as the second -a)")

int done = 0, skipped = 0
def newClasses = [] as LinkedHashSet
project.getImageList().each { entry ->
    def region = entry.getImageName()
    def f = new File(dir, "${region}.${SUFFIX}.geojson")
    if (!f.isFile()) { println "  ${region}: no ${f.getName()}, skipped"; skipped++; return }
    def objs = PathIO.readObjects(f.toPath())
    if (!objs) { println "  ${region}: ${f.getName()} is empty, skipped"; skipped++; return }
    if (objs.any { it.getPathClass() == null }) {
        println "  WARNING ${region}: ${f.getName()} has objects without a class; skipped"; skipped++; return
    }
    def classes = objs.collect { it.getPathClass().toString() } as Set
    def imageData = entry.readImageData()
    def hier = imageData.getHierarchy()
    def old = hier.getAnnotationObjects().findAll { it.getPathClass() != null && it.getPathClass().toString() in classes }
    hier.removeObjects(old, true)
    objs.each { it.setLocked(false) }
    hier.addObjects(objs)
    entry.saveImageData(imageData)
    imageData.getServer().close()
    objs.each { newClasses << it.getPathClass() }
    println "  ${region}: ${objs.size()} object(s) of ${classes.join(', ')} imported (${old.size()} old removed)"
    done++
}
def have = project.getPathClasses() as List
def add = newClasses.findAll { pc -> !have.any { it.toString() == pc.toString() } }
if (add) project.setPathClasses(have + add)
project.syncChanges()
println "Done: ${done} image(s) imported, ${skipped} skipped" + (add ? "; classes added: ${add.join(', ')}" : '')
