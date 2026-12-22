/**
 * Create one QuPath project per TMA (slide) from a folder of region OME-TIFFs (QuPath 0.7.0).
 *
 * Run it on the machine where the images will be annotated: a QuPath project stores the image paths,
 * so a project built elsewhere and copied over does not find its images.
 *
 * Input:  IMAGES_DIR with <slide>_regNNN.ome.tif (+ .json sidecars from tools/region_to_ome.py), also in
 *         subfolders. Output: PROJECTS_DIR/<slide>/project.qpproj, one per slide.
 *   - image names = unique_region (file name without .ome.tif);
 *   - image type fluorescence; channel names and colours come from the file;
 *   - the annotation classes (<layer>: <label>) are set in every project from the project's class file
 *     (projects/<name>/qupath_classes.csv: layer,label,color_rgb_hex,...; # lines are comments): CLASSES_FILE,
 *     or, when that is empty, the qupath_classes.csv in IMAGES_DIR or in a folder below it, the one closest to
 *     IMAGES_DIR (annotation_trial.sh prepare puts it into every download folder). No class file: the script stops (there is no built-in list any more, so a
 *     project can't end up with another project's classes);
 *   - the slide offset from the sidecar is stored as image metadata (offset_x_px, offset_y_px);
 *   - channel display ranges from <unique_region>.display.json (tools/display_ranges.py), if present, are set
 *     for new images (existing images: tools/qupath/apply_display_ranges.groovy);
 *   - running it again adds only images that are not in the project yet; nothing is removed.
 *
 * GUI: set IMAGES_DIR (and PROJECTS_DIR) below, open in Automate > Script editor, Run.
 *      Then File > Open project > PROJECTS_DIR/<slide>/project.qpproj.
 * Command line:
 *   "QuPath-0.7.0 (console).exe" script create_projects.groovy -a "D:\topgut\ome" -a "D:\topgut\qupath" [-a "<classes.csv>"]
 */
import com.google.gson.JsonParser
import qupath.lib.display.ImageDisplay
import java.awt.image.BufferedImage
import qupath.lib.common.ColorTools
import qupath.lib.images.ImageData
import qupath.lib.images.servers.ImageServerProvider
import qupath.lib.objects.classes.PathClass
import qupath.lib.projects.ProjectIO
import qupath.lib.projects.Projects

// ------------------------------------------------------------------ settings
String IMAGES_DIR = ''      // e.g. 'D:/topgut/ome'   (forward slashes or doubled backslashes)
String PROJECTS_DIR = ''    // e.g. 'D:/topgut/qupath'; empty: next to IMAGES_DIR, named <IMAGES_DIR>_qupath
String CLASSES_FILE = ''    // e.g. 'D:/topgut/qupath_classes.csv' (copy of projects/<name>/qupath_classes.csv); empty: the qupath_classes.csv in or below IMAGES_DIR

// A project made with an older class file keeps its old classes (classes are only added, never removed):
// start a new project folder for a changed list, or remove a class by hand (class list, right-click).
def CLASSES = []
// ------------------------------------------------------------------

def a = binding.hasVariable('args') ? (args as List) : []
if (a.size() >= 1 && a[0]) IMAGES_DIR = a[0]
if (a.size() >= 2 && a[1]) PROJECTS_DIR = a[1]
if (a.size() >= 3 && a[2]) CLASSES_FILE = a[2]
if (!CLASSES_FILE && IMAGES_DIR && new File(IMAGES_DIR).isDirectory()) {
    // the qupath_classes.csv in IMAGES_DIR or in a folder below it (the download/ folder has one); of several,
    // the one closest to IMAGES_DIR, and it must be the only one at that depth
    def root = new File(IMAGES_DIR).getCanonicalFile()
    def found = []
    root.eachFileRecurse { f -> if (f.isFile() && f.getName() == 'qupath_classes.csv') found << f.getCanonicalFile() }
    def depth = { File f -> f.getPath().substring(root.getPath().length()).split(/[\\\/]/).findAll { it }.size() }
    if (found) {
        int dmin = found.collect { depth(it) }.min()
        def nearest = found.findAll { depth(it) == dmin }
        if (nearest.size() > 1)
            throw new IllegalArgumentException("Several qupath_classes.csv at the same level under ${root}: " +
                    "${nearest*.getPath().join(', ')}. Set CLASSES_FILE at the top of the script to the one to use")
        CLASSES_FILE = nearest[0].getPath()
        if (found.size() > 1)
            println "Note: ${found.size()} qupath_classes.csv under ${root}; using the one closest to it: ${CLASSES_FILE}"
    }
}
if (!CLASSES_FILE)
    throw new IllegalArgumentException("No class file: no qupath_classes.csv in or below IMAGES_DIR (${IMAGES_DIR}). " +
            'Set CLASSES_FILE at the top of the script, or copy the qupath_classes.csv of the download folder there')
if (CLASSES_FILE) {
    def cf = new File(CLASSES_FILE)
    if (!cf.isFile()) throw new IllegalArgumentException("Not a file: ${cf}")
    def lines = cf.readLines('UTF-8').collect { it.trim() }.findAll { it && !it.startsWith('#') }
    def header = lines[0].split(',').collect { it.trim() }
    def iL = header.indexOf('layer'), iB = header.indexOf('label'), iC = header.indexOf('color_rgb_hex')
    if (iL < 0 || iB < 0 || iC < 0) throw new IllegalArgumentException("${cf}: needs columns layer,label,color_rgb_hex")
    CLASSES = lines.drop(1).collect { line ->
        def f = line.split(',', -1).collect { it.trim() }
        def hex = f[iC].replace('#', '')
        if (!(hex ==~ /[0-9A-Fa-f]{6}/)) throw new IllegalArgumentException("${cf}: colour '${f[iC]}' is not RRGGBB")
        ["${f[iL]}: ${f[iB]}".toString(), [Integer.parseInt(hex[0..1], 16), Integer.parseInt(hex[2..3], 16), Integer.parseInt(hex[4..5], 16)]]
    }
    println "${CLASSES.size()} classes from ${cf}"
}
if (!IMAGES_DIR)
    throw new IllegalArgumentException('Set IMAGES_DIR at the top of the script (or pass it with -a)')
def imagesDir = new File(IMAGES_DIR).getCanonicalFile()
if (!imagesDir.isDirectory())
    throw new IllegalArgumentException("Not a folder: ${imagesDir}")
def projectsDir = PROJECTS_DIR ? new File(PROJECTS_DIR).getCanonicalFile() : new File(imagesDir.getParentFile(), imagesDir.getName() + '_qupath')

// OME-TIFFs grouped by slide
def bySlide = new TreeMap<String, List<File>>()
imagesDir.eachFileRecurse { f ->
    if (!f.isFile() || !f.getName().endsWith('.ome.tif') || f.getName().contains('.part')) return
    def region = f.getName().replaceAll(/\.ome\.tif$/, '')
    def m = region =~ /^(.+)_reg\d+$/
    if (!m.matches()) { println "SKIP (not <slide>_regNNN.ome.tif): ${f}"; return }
    bySlide.computeIfAbsent(m.group(1)) { [] } << f
}
if (bySlide.isEmpty())
    throw new IllegalArgumentException("No <slide>_regNNN.ome.tif in ${imagesDir}")
println "${bySlide.values().sum { it.size() }} OME-TIFFs of ${bySlide.size()} slides in ${imagesDir}"

def pathClasses = CLASSES.collect { name, rgb -> PathClass.fromString(name, ColorTools.packRGB(rgb[0], rgb[1], rgb[2])) }

bySlide.each { slide, files ->
    def dir = new File(projectsDir, slide)
    def projFile = new File(dir, ProjectIO.DEFAULT_PROJECT_NAME + '.' + ProjectIO.DEFAULT_PROJECT_EXTENSION)
    def project
    if (projFile.exists()) {
        project = ProjectIO.loadProject(projFile, BufferedImage)
        println "== ${slide}: existing project ${projFile}"
    } else {
        dir.mkdirs()
        project = Projects.createProject(dir, BufferedImage)
        println "== ${slide}: new project ${projFile}"
    }
    // classes: keep the ones already in the project (e.g. added by hand), add missing ones
    def have = project.getPathClasses() as List
    def add = pathClasses.findAll { pc -> !have.any { it.toString() == pc.toString() } }
    if (add) project.setPathClasses(have + add)

    def names = project.getImageList().collect { it.getImageName() } as Set
    files.sort { it.getName() }.each { f ->
        def region = f.getName().replaceAll(/\.ome\.tif$/, '')
        if (region in names) { println "  ${region}: already in the project"; return }
        def support = ImageServerProvider.getPreferredUriImageSupport(BufferedImage, f.toURI().toString())
        if (support == null || support.getBuilders().isEmpty()) { println "  ERROR ${region}: QuPath cannot read ${f}"; return }
        def entry = project.addImage(support.getBuilders().get(0))
        entry.setImageName(region)
        def side = new File(f.getParentFile(), region + '.json')
        if (side.exists()) {
            def meta = JsonParser.parseString(side.getText('UTF-8')).getAsJsonObject()
            entry.getMetadata().put('unique_region', region)
            entry.getMetadata().put('slide', meta.get('slide').getAsString())
            def off = meta.get('offset_px')
            if (off != null && off.isJsonObject()) {
                entry.getMetadata().put('offset_x_px', off.getAsJsonObject().get('x').getAsString())
                entry.getMetadata().put('offset_y_px', off.getAsJsonObject().get('y').getAsString())
            }
        } else {
            println "  WARNING ${region}: no sidecar ${side.getName()} (slide offset not stored)"
        }
        def imageData = entry.readImageData()
        imageData.setImageType(ImageData.ImageType.FLUORESCENCE)
        def dispFile = new File(f.getParentFile(), region + '.display.json')
        def dispNote = ''
        if (dispFile.isFile()) {
            def ranges = JsonParser.parseString(dispFile.getText('UTF-8')).getAsJsonObject().getAsJsonArray('channels')
            def display = ImageDisplay.create(imageData)
            def chans = display.availableChannels()
            def namesOk = chans.size() == ranges.size() && (0..<chans.size()).every { i ->
                chans[i].getName().replaceAll(/ \(C\d+\)$/, '') == ranges.get(i).getAsJsonObject().get('name').getAsString() }
            if (namesOk) {
                chans.eachWithIndex { ch, i ->
                    def r = ranges.get(i).getAsJsonObject()
                    display.setMinMaxDisplay(ch, r.get('min').getAsFloat(), r.get('max').getAsFloat())
                }
                imageData.setProperty(ImageDisplay.class.getName(), display.toJSON(false))
                dispNote = ', display ranges set'
            } else {
                println "  WARNING ${region}: ${dispFile.getName()} does not match the channels; display ranges not set"
            }
        }
        entry.saveImageData(imageData)
        try {
            entry.setThumbnail(qupath.lib.gui.commands.ProjectCommands.getThumbnailRGB(imageData.getServer()))
        } catch (Throwable t) {
            println "  (no thumbnail: ${t.getClass().getSimpleName()})"
        }
        imageData.getServer().close()
        def s = imageData.getServer()
        println "  ${region}: added (${s.nChannels()} channels, ${s.getWidth()}x${s.getHeight()} px, " +
                "${String.format('%.4f', s.getPixelCalibration().getAveragedPixelSizeMicrons())} µm${dispNote})"
    }
    project.syncChanges()
}
println "Done. Projects in ${projectsDir}"
