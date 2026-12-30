// Reading and writing a mesh directory: tables as OGR layers, one dataset per
// table, plus a JSON manifest. FORMAT.md is the spec.
#ifndef GDAL_MESH_MESHIO_HPP
#define GDAL_MESH_MESHIO_HPP

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "pool.hpp"
#include "refine.hpp"
#include "triangulate.hpp"

#include "cpl_json.h"
#include "gdal_priv.h"
#include "gdalalgorithm.h"
#include "ogrsf_frmts.h"

namespace gdalmesh
{

constexpr const char *FORMAT_VERSION = "0.1.0-draft";
constexpr const char *MANIFEST_NAME = "manifest.json";

struct Column;
struct MeshDir;
struct MeshTables;

// Writes tables, each with an OGR driver, into one directory.
class MeshWriter
{
  public:
    MeshWriter() = default;
    MeshWriter(const MeshWriter &) = delete;
    MeshWriter &operator=(const MeshWriter &) = delete;

    // Unless Finish() succeeded, removes the files written, and the directory
    // if that leaves it empty.
    ~MeshWriter();

    // osFormat: an OGR driver name, or empty for Parquet, else CSV. An
    // existing directory is an error, unless bOverwrite and it is a mesh.
    bool Open(const std::string &osDir, const std::string &osFormat,
              bool bOverwrite);

    // The features table is written as the layers are read. It has columns
    // feature, layer and fid, then the fields of all layers. Fields with the
    // same name become one, of a type that holds both.
    bool StartFeatures(const std::vector<OGRLayer *> &layers);
    bool AddFeature(int32_t feature, int32_t layer, const OGRFeature *poSrc);

    // Writes the pool, with poMesh the triangles form, and the manifest.
    // dfSnap is the grid step, or 0.
    bool Finish(const Pool &pool, const Mesh *poMesh,
                const std::string &osRule, double dfSnap,
                const OGRSpatialReference *poSRS);

    // Instead of StartFeatures() to Finish(): the refined triangles of
    // source, whose other tables are copied. The table format must be the
    // same as there. tables is source's, and its z and m are filled up.
    bool FinishRefined(const MeshDir &source, MeshTables &tables,
                       const Refined &refined, const RefineOptions &options);

  private:
    bool WriteTable(const char *pszName, const std::vector<Column> &cols,
                    size_t nRows);
    bool WriteVertices(const std::vector<double> &x,
                       const std::vector<double> &y, std::vector<double> &z,
                       std::vector<double> &m,
                       const std::vector<int8_t> *origin);
    bool WriteTriangles(const Mesh &mesh);
    std::string Path(const std::string &osFile) const;
    std::unique_ptr<GDALDataset> Create(const char *pszName, OGRLayer *&poLayer);
    bool Close(std::unique_ptr<GDALDataset> poDS, const char *pszName);

    GDALDriver *m_driver = nullptr;
    std::string m_dir;
    std::string m_ext;
    std::map<std::string, std::string> m_tables;
    std::map<std::string, std::string> m_renamed;  // source field -> column
    std::unique_ptr<GDALDataset> m_features;
    OGRLayer *m_featureLayer = nullptr;
    std::vector<std::string> m_written;  // removed on failure
    bool m_open = false;
    std::vector<std::string> m_layers;
    std::vector<std::vector<int>> m_fieldMap;  // per layer: field -> column
    std::vector<std::string> m_columns;        // of features
    int64_t m_nFeatures = 0;
};

// An open mesh directory.
struct MeshDir
{
    std::string dir;
    CPLJSONObject manifest;
    std::map<std::string, std::string> tables;

    bool Open(const std::string &osDir);
    std::unique_ptr<GDALDataset> OpenTable(const std::string &osName) const;

    // The vertices table as a point layer in the mesh's CRS, with all its
    // columns still there as fields.
    std::unique_ptr<GDALDataset> OpenVerticesAsPoints() const;
};

// The tables of the triangles form that refining needs. Vertices are the
// input's, then crossings, then those added before.
struct MeshTables
{
    Pool pool;  // without edges, path parts and counts
    Mesh mesh;  // without sets; tri_set is -1 where nothing covers
    FillRule rule = FillRule::NonZero;
    size_t n_input = 0, n_crossings = 0;
};

// False when a table cannot be read, or refers to rows that do not exist.
bool ReadMeshTables(const MeshDir &dir, MeshTables &out);

// True if osPath is a directory whose manifest says it is a mesh.
bool IsMeshDirectory(const std::string &osPath);

// Reads columns of a table as T, in row order. False on a missing column, a
// read error, or a null, other than in triangles.set_id, read as -1, and in
// vertices.z and m, read as NaN.
template <class T>
bool ReadColumns(const MeshDir &mesh, const char *pszTable,
                 const std::vector<const char *> &names,
                 std::vector<std::vector<T>> &out)
{
    auto poDS = mesh.OpenTable(pszTable);
    if (!poDS)
        return false;
    auto poLayer = poDS->GetLayer(0);
    std::vector<int> idx;
    for (const char *pszName : names)
    {
        idx.push_back(poLayer->GetLayerDefn()->GetFieldIndex(pszName));
        if (idx.back() < 0)
        {
            CPLError(CE_Failure, CPLE_AppDefined, "Table %s has no column %s",
                     pszTable, pszName);
            return false;
        }
    }
    out.assign(names.size(), {});
    CPLErrorReset();
    for (auto &&poFeature : poLayer)
    {
        for (size_t i = 0; i < idx.size(); ++i)
        {
            if (!poFeature->IsFieldSetAndNotNull(idx[i]))
            {
                if constexpr (std::is_same_v<T, double>)
                {
                    if (EQUAL(pszTable, "vertices") &&
                        (EQUAL(names[i], "z") || EQUAL(names[i], "m")))
                    {
                        out[i].push_back(std::numeric_limits<T>::quiet_NaN());
                        continue;
                    }
                }
                if (EQUAL(names[i], "set_id") && EQUAL(pszTable, "triangles"))
                {
                    out[i].push_back(-1);
                    continue;
                }
                CPLError(CE_Failure, CPLE_AppDefined, "Table %s: null in %s",
                         pszTable, names[i]);
                return false;
            }
            if constexpr (std::is_same_v<T, double>)
                out[i].push_back(poFeature->GetFieldAsDouble(idx[i]));
            else
                out[i].push_back(poFeature->GetFieldAsInteger64(idx[i]));
        }
    }
    return CPLGetLastErrorType() != CE_Failure;
}

GDALAlgorithm *NewCreateAlgorithm();
GDALAlgorithm *NewDissolveAlgorithm();
GDALAlgorithm *NewExportAlgorithm();
GDALAlgorithm *NewInfoAlgorithm();
GDALAlgorithm *NewRefineAlgorithm();

}  // namespace gdalmesh

#endif
