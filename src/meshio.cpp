#include "meshio.hpp"

#include <algorithm>
#include <array>
#include <set>
#include <vector>

#include "cpl_conv.h"
#include "cpl_string.h"
#include "cpl_vsi.h"
#include "cpl_vsi_virtual.h"
#include "ogr_recordbatch.h"

namespace gdalmesh
{

namespace
{

// A column pointing into a Pool or Mesh. NaN, and negative int32, are written
// as null.
struct Column
{
    enum Type
    {
        Int32,
        Float64,
        Bool,
        Origin  // int8 code: a string, by OriginName()
    };

    const char *name;
    Type type;
    const void *data;

    Column(const char *n, const std::vector<int32_t> &v)
        : name(n), type(Int32), data(v.data())
    {
    }

    Column(const char *n, const std::vector<double> &v)
        : name(n), type(Float64), data(v.data())
    {
    }

    Column(const char *n, const std::vector<int8_t> &v, Type t)
        : name(n), type(t), data(v.data())
    {
    }

    const char *Format() const
    {
        return type == Int32 ? "i" : type == Float64 ? "g" : type == Bool ? "b"
                                                                          : "u";
    }

    bool IsNull(int64_t i) const
    {
        return type == Int32     ? static_cast<const int32_t *>(data)[i] < 0
               : type == Float64 ? std::isnan(static_cast<const double *>(data)[i])
                                 : false;
    }

    int8_t Code(int64_t i) const
    {
        return static_cast<const int8_t *>(data)[i];
    }
};

const char *OriginName(int8_t code)
{
    return code ? "crossing" : "input";
}

std::string Extension(GDALDriver *poDriver)
{
    const char *pszExt = poDriver->GetMetadataItem(GDAL_DMD_EXTENSION);
    if (pszExt && pszExt[0])
        return pszExt;
    const CPLStringList aosExts(CSLTokenizeString(
        poDriver->GetMetadataItem(GDAL_DMD_EXTENSIONS)));
    return aosExts.size() > 0 ? aosExts[0] : "dat";
}

// The schema and arrays point into vectors owned by the caller; release only
// marks them released, as WriteArrowBatch may call it.
void ReleaseSchema(ArrowSchema *s)
{
    s->release = nullptr;
}

void ReleaseArray(ArrowArray *a)
{
    a->release = nullptr;
}

bool WriteColumns(OGRLayer *poLayer, const std::vector<Column> &cols,
                  int64_t nRows)
{
    constexpr int64_t BATCH_ROWS = 1 << 20;
    const size_t n = cols.size();
    for (const auto &c : cols)
    {
        OGRFieldDefn oField(c.name, c.type == Column::Float64  ? OFTReal
                                    : c.type == Column::Origin ? OFTString
                                                               : OFTInteger);
        if (c.type == Column::Bool)
            oField.SetSubType(OFSTBoolean);
        if (poLayer->CreateField(&oField) != OGRERR_NONE)
            return false;
    }
    for (int64_t start = 0; start < nRows; start += BATCH_ROWS)
    {
        const int64_t len = std::min(BATCH_ROWS, nRows - start);
        const auto nBytes = static_cast<size_t>((len + 7) / 8);
        std::vector<ArrowSchema> schemas(n);
        std::vector<ArrowSchema *> schemaPtrs(n);
        std::vector<ArrowArray> arrays(n);
        std::vector<ArrowArray *> arrayPtrs(n);
        std::vector<std::array<const void *, 3>> buffers(n);
        std::vector<std::vector<uint8_t>> validity(n), bits(n);
        std::vector<std::vector<int32_t>> offsets(n);
        std::vector<std::string> text(n);
        auto setBit = [](std::vector<uint8_t> &v, int64_t k)
        {
            v[static_cast<size_t>(k / 8)] |= static_cast<uint8_t>(1 << (k % 8));
        };
        for (size_t i = 0; i < n; ++i)
        {
            const Column &c = cols[i];
            schemas[i] = ArrowSchema{};
            schemas[i].format = c.Format();
            schemas[i].name = c.name;
            schemas[i].flags = ARROW_FLAG_NULLABLE;
            schemas[i].release = ReleaseSchema;
            schemaPtrs[i] = &schemas[i];

            arrays[i] = ArrowArray{};
            arrays[i].n_buffers = 2;
            buffers[i] = {nullptr, nullptr, nullptr};
            if (c.type == Column::Bool)
            {
                bits[i].assign(nBytes, 0);
                for (int64_t k = 0; k < len; ++k)
                    if (c.Code(start + k))
                        setBit(bits[i], k);
                buffers[i][1] = bits[i].data();
            }
            else if (c.type == Column::Origin)
            {
                offsets[i].push_back(0);
                for (int64_t k = 0; k < len; ++k)
                {
                    text[i] += OriginName(c.Code(start + k));
                    offsets[i].push_back(static_cast<int32_t>(text[i].size()));
                }
                buffers[i][1] = offsets[i].data();
                buffers[i][2] = text[i].data();
                arrays[i].n_buffers = 3;
            }
            else
            {
                const size_t size = c.type == Column::Int32 ? 4 : 8;
                buffers[i][1] = static_cast<const GByte *>(c.data) +
                                static_cast<size_t>(start) * size;
                validity[i].assign(nBytes, 0);
                for (int64_t k = 0; k < len; ++k)
                {
                    if (c.IsNull(start + k))
                        ++arrays[i].null_count;
                    else
                        setBit(validity[i], k);
                }
                if (arrays[i].null_count)
                    buffers[i][0] = validity[i].data();
            }
            arrays[i].length = len;
            arrays[i].buffers = buffers[i].data();
            arrays[i].release = ReleaseArray;
            arrayPtrs[i] = &arrays[i];
        }
        ArrowSchema schema{};
        schema.format = "+s";
        schema.name = "";
        schema.n_children = static_cast<int64_t>(n);
        schema.children = schemaPtrs.data();
        schema.release = ReleaseSchema;
        const void *structBuffers[1] = {nullptr};
        ArrowArray array{};
        array.length = len;
        array.n_buffers = 1;
        array.buffers = structBuffers;
        array.n_children = static_cast<int64_t>(n);
        array.children = arrayPtrs.data();
        array.release = ReleaseArray;
        if (!poLayer->WriteArrowBatch(&schema, &array, nullptr))
            return false;
    }
    return true;
}

// Writes vertices as CSV, coordinates with 17 significant digits. OGR's CSV driver
// writes 15, which can make two vertices one.
bool WriteExactCSV(const std::string &osPath, const std::vector<Column> &cols,
                   size_t nRows)
{
    VSIVirtualHandleUniquePtr fp(VSIFOpenL(osPath.c_str(), "wb"));
    VSIVirtualHandleUniquePtr fpt(VSIFOpenL((osPath + "t").c_str(), "wb"));
    if (!fp || !fpt)
    {
        CPLError(CE_Failure, CPLE_FileIO, "Cannot create %s", osPath.c_str());
        return false;
    }
    std::string osHeader, osTypes, osOut;
    for (const auto &c : cols)
    {
        osHeader += (osHeader.empty() ? "" : ",") + std::string(c.name);
        osTypes += osTypes.empty() ? "" : ",";
        osTypes += c.type == Column::Float64 ? "Real" : "String";
    }
    osOut = osHeader + "\n";
    osTypes += "\n";
    bool ok = fpt->Write(osTypes.data(), 1, osTypes.size()) == osTypes.size();
    for (size_t i = 0; i < nRows && ok; ++i)
    {
        for (size_t k = 0; k < cols.size(); ++k)
        {
            char szValue[32] = "";
            const auto row = static_cast<int64_t>(i);
            osOut += k ? "," : "";
            if (cols[k].type == Column::Origin)
                osOut += OriginName(cols[k].Code(row));
            else if (!cols[k].IsNull(row))
                CPLsnprintf(szValue, sizeof szValue, "%.17g",
                            static_cast<const double *>(cols[k].data)[i]);
            osOut += szValue;
        }
        osOut += '\n';
        if (osOut.size() > 1 << 20)
        {
            ok = fp->Write(osOut.data(), 1, osOut.size()) == osOut.size();
            osOut.clear();
        }
    }
    ok = ok && fp->Write(osOut.data(), 1, osOut.size()) == osOut.size();
    ok = fp->Close() == 0 && ok;
    ok = fpt->Close() == 0 && ok;
    if (!ok)
        CPLError(CE_Failure, CPLE_FileIO, "Cannot write %s", osPath.c_str());
    return ok;
}

// Table files sit in the mesh directory itself.
bool IsPlainFileName(const std::string &osFile)
{
    return !osFile.empty() && osFile != "." && osFile != ".." &&
           osFile.find_first_of("/\\") == std::string::npos;
}

const char *RoleName(Role role)
{
    switch (role)
    {
        case Role::Shell:
            return "shell";
        case Role::Hole:
            return "hole";
        case Role::Line:
            return "line";
        case Role::Point:
            break;
    }
    return "point";
}

}  // namespace

/************************************************************************/
/*                              MeshWriter                              */
/************************************************************************/

MeshWriter::~MeshWriter()
{
    if (!m_open)
        return;
    m_features.reset();
    CPLErrorStateBackuper oBackuper(CPLQuietErrorHandler);
    VSIStatBufL sStat;
    for (const auto &osPath : m_written)
        if (VSIStatL(osPath.c_str(), &sStat) == 0)
            CPL_IGNORE_RET_VAL(VSIUnlink(osPath.c_str()));
    // Fails when anything else is in there, as it should.
    CPL_IGNORE_RET_VAL(VSIRmdir(m_dir.c_str()));
}

std::string MeshWriter::Path(const std::string &osFile) const
{
    return CPLFormFilenameSafe(m_dir.c_str(), osFile.c_str(), nullptr);
}

bool MeshWriter::Open(const std::string &osDir, const std::string &osFormat,
                      bool bOverwrite)
{
    m_dir = osDir;
    const char *pszFormat = !osFormat.empty() ? osFormat.c_str()
                            : GDALGetDriverByName("Parquet") ? "Parquet"
                                                             : "CSV";
    m_driver = GetGDALDriverManager()->GetDriverByName(pszFormat);
    if (!m_driver || !m_driver->GetMetadataItem(GDAL_DCAP_VECTOR) ||
        !m_driver->GetMetadataItem(GDAL_DCAP_CREATE))
    {
        CPLError(CE_Failure, CPLE_AppDefined,
                 "%s is not available as a driver that can write tables",
                 pszFormat);
        return false;
    }
    m_ext = Extension(m_driver);

    VSIStatBufL sStat;
    if (VSIStatL(osDir.c_str(), &sStat) == 0)
    {
        // Only ever replace files that a mesh manifest lists.
        if (!IsMeshDirectory(osDir))
        {
            CPLError(CE_Failure, CPLE_AppDefined,
                     "%s exists and is not a mesh directory", osDir.c_str());
            return false;
        }
        if (!bOverwrite)
        {
            CPLError(CE_Failure, CPLE_AppDefined,
                     "%s exists; use --overwrite to replace it", osDir.c_str());
            return false;
        }
        MeshDir oOld;
        if (!oOld.Open(osDir))
            return false;
        // The manifest goes first, so that a failure part way leaves no mesh.
        std::vector<std::string> files{MANIFEST_NAME};
        for (const auto &kv : oOld.tables)
        {
            files.push_back(kv.second);
            if (EQUAL(CPLGetExtensionSafe(kv.second.c_str()).c_str(), "csv"))
                files.push_back(kv.second + "t");
        }
        for (const auto &osFile : files)
        {
            const std::string osPath = Path(osFile);
            if (VSIStatL(osPath.c_str(), &sStat) == 0 &&
                VSIUnlink(osPath.c_str()) != 0)
            {
                CPLError(CE_Failure, CPLE_FileIO, "Cannot remove %s",
                         osPath.c_str());
                return false;
            }
        }
        m_open = true;
        return true;
    }
    if (VSIMkdirRecursive(osDir.c_str(), 0755) != 0)
    {
        CPLError(CE_Failure, CPLE_FileIO, "Cannot create directory %s",
                 osDir.c_str());
        return false;
    }
    m_open = true;
    return true;
}

std::unique_ptr<GDALDataset> MeshWriter::Create(const char *pszName,
                                                OGRLayer *&poLayer)
{
    const std::string osPath = Path(std::string(pszName) + "." + m_ext);
    m_written.push_back(osPath);
    m_written.push_back(osPath + "t");  // CSV types
    std::unique_ptr<GDALDataset> poDS(
        m_driver->Create(osPath.c_str(), 0, 0, 0, GDT_Unknown, nullptr));
    if (!poDS)
        return nullptr;
    CPLStringList aosLCO;
    if (EQUAL(m_driver->GetDescription(), "CSV"))
        aosLCO.SetNameValue("CREATE_CSVT", "YES");
    poLayer = poDS->CreateLayer(pszName, nullptr, wkbNone, aosLCO.List());
    return poLayer ? std::move(poDS) : nullptr;
}

bool MeshWriter::Close(std::unique_ptr<GDALDataset> poDS, const char *pszName)
{
    if (poDS->Close() != CE_None)
        return false;
    m_tables[pszName] = std::string(pszName) + "." + m_ext;
    return true;
}

bool MeshWriter::StartFeatures(const std::vector<OGRLayer *> &layers)
{
    m_features = Create("features", m_featureLayer);
    if (!m_features)
        return false;

    // Field names are compared without case, as many readers do.
    const std::set<CPLString> oReserved{"feature", "layer", "fid"};
    std::set<CPLString> oTaken(oReserved);
    for (const auto *poLayer : layers)
        for (const auto *poField : poLayer->GetLayerDefn()->GetFields())
            oTaken.insert(CPLString(poField->GetNameRef()).tolower());

    std::vector<OGRFieldDefn> fields;
    for (const auto &[pszName, eType] :
         std::vector<std::pair<const char *, OGRFieldType>>{
             {"feature", OFTInteger}, {"layer", OFTInteger}, {"fid", OFTInteger64}})
        fields.emplace_back(pszName, eType);
    std::map<CPLString, int> oColumn;  // source name -> column
    for (const auto *poLayer : layers)
    {
        m_layers.push_back(poLayer->GetName());
        m_fieldMap.emplace_back();
        for (const auto *poField : poLayer->GetLayerDefn()->GetFields())
        {
            const std::string osName = poField->GetNameRef();
            const CPLString osKey = CPLString(osName).tolower();
            const auto it = oColumn.find(osKey);
            if (it != oColumn.end())
            {
                m_fieldMap.back().push_back(it->second);
                auto &oField = fields[static_cast<size_t>(it->second)];
                const auto a = oField.GetType(), b = poField->GetType();
                auto isInt = [](OGRFieldType t)
                { return t == OFTInteger || t == OFTInteger64; };
                if (a == b)
                {
                    if (oField.GetSubType() != poField->GetSubType())
                        oField.SetSubType(OFSTNone);
                }
                else
                {
                    oField.SetSubType(OFSTNone);
                    oField.SetType(isInt(a) && isInt(b) ? OFTInteger64
                                   : (isInt(a) || a == OFTReal) &&
                                           (isInt(b) || b == OFTReal)
                                       ? OFTReal
                                       : OFTString);
                }
                oField.SetWidth(0);
                oField.SetPrecision(0);
                continue;
            }
            OGRFieldDefn oField(poField);
            // Rules of the source table need not hold here.
            oField.SetNullable(true);
            oField.SetUnique(false);
            oField.SetDefault(nullptr);
            oField.SetDomainName("");
            if (oReserved.count(osKey))
            {
                std::string osNew = "src_" + osName;
                while (!oTaken.insert(CPLString(osNew).tolower()).second)
                    osNew = "src_" + osNew;
                oField.SetName(osNew.c_str());
                m_renamed[osName] = osNew;
            }
            oColumn[osKey] = static_cast<int>(fields.size());
            m_fieldMap.back().push_back(static_cast<int>(fields.size()));
            fields.push_back(oField);
        }
    }
    for (const auto &oField : fields)
        m_columns.push_back(oField.GetNameRef());
    for (const auto &oField : fields)
        if (m_featureLayer->CreateField(&oField) != OGRERR_NONE)
            return false;
    if (m_featureLayer->GetLayerDefn()->GetFieldCount() !=
        static_cast<int>(fields.size()))
    {
        CPLError(CE_Failure, CPLE_AppDefined,
                 "%s cannot hold all the fields of the input",
                 m_driver->GetDescription());
        return false;
    }
    return true;
}

bool MeshWriter::AddFeature(int32_t feature, int32_t layer,
                            const OGRFeature *poSrc)
{
    OGRFeature oFeature(m_featureLayer->GetLayerDefn());
    oFeature.SetFieldsFrom(poSrc, m_fieldMap[static_cast<size_t>(layer)].data());
    oFeature.SetField(0, feature);
    oFeature.SetField(1, layer);
    oFeature.SetField(2, static_cast<GIntBig>(poSrc->GetFID()));
    ++m_nFeatures;
    return m_featureLayer->CreateFeature(&oFeature) == OGRERR_NONE;
}

bool MeshWriter::Finish(const Pool &p, const Mesh *poMesh,
                        const std::string &osRule, double dfSnap,
                        const OGRSpatialReference *poSRS)
{
    if (!Close(std::move(m_features), "features"))
        return false;

    auto numeric = [this](const char *pszName, const std::vector<Column> &cols,
                          size_t nRows)
    {
        OGRLayer *poLayer = nullptr;
        auto poDS = Create(pszName, poLayer);
        return poDS &&
               WriteColumns(poLayer, cols, static_cast<int64_t>(nRows)) &&
               Close(std::move(poDS), pszName);
    };
    // Input vertices, then crossings, which have no z or m.
    const size_t nInput = p.x.size();
    const size_t nVertices = nInput + (poMesh ? poMesh->cross_x.size() : 0);
    std::vector<double> x(p.x), y(p.y), z(p.z), m(p.m);
    std::vector<int8_t> origin;
    if (poMesh)
    {
        x.insert(x.end(), poMesh->cross_x.begin(), poMesh->cross_x.end());
        y.insert(y.end(), poMesh->cross_y.begin(), poMesh->cross_y.end());
        origin.assign(nInput, 0);
        origin.resize(nVertices, 1);
    }
    std::vector<Column> vcols{{"x", x}, {"y", y}};
    for (auto *pCol : {&z, &m})
    {
        if (!pCol->empty())
        {
            pCol->resize(nVertices, std::numeric_limits<double>::quiet_NaN());
            vcols.push_back({pCol == &z ? "z" : "m", *pCol});
        }
    }
    if (poMesh)
        vcols.push_back({"origin", origin, Column::Origin});
    if (EQUAL(m_driver->GetDescription(), "CSV"))
    {
        m_written.push_back(Path("vertices.csv"));
        m_written.push_back(Path("vertices.csvt"));
        if (!WriteExactCSV(Path("vertices.csv"), vcols, nVertices))
            return false;
        m_tables["vertices"] = "vertices.csv";
    }
    else if (!numeric("vertices", vcols, nVertices))
        return false;
    if (
        !numeric("segments",
                 {{"s0", p.s0},
                  {"s1", p.s1},
                  {"path", p.seg_path},
                  {"edge", p.seg_edge}},
                 p.s0.size()) ||
        !numeric("edges",
                 {{"e0", p.e0}, {"e1", p.e1}, {"count", p.count}},
                 p.e0.size()))
        return false;

    if (poMesh)
    {
        std::vector<int32_t> v[3], c[2];
        for (size_t i = 0; i < poMesh->tri.size(); ++i)
            v[i % 3].push_back(poMesh->tri[i]);
        for (size_t i = 0; i < poMesh->constraint.size(); ++i)
            c[i % 2].push_back(poMesh->constraint[i]);
        if (!numeric("triangles",
                     {{"v0", v[0]},
                      {"v1", v[1]},
                      {"v2", v[2]},
                      {"set_id", poMesh->tri_set}},
                     poMesh->Triangles()) ||
            !numeric("constraints", {{"v0", c[0]}, {"v1", c[1]}},
                     poMesh->Constraints()) ||
            !numeric("edge_sources",
                     {{"edge", poMesh->src_edge},
                      {"segment", poMesh->src_segment},
                      {"forward", poMesh->src_forward, Column::Bool}},
                     poMesh->src_edge.size()) ||
            !numeric("set_features",
                     {{"set_id", poMesh->set_id},
                      {"feature", poMesh->set_feature}},
                     poMesh->set_id.size()))
            return false;
    }

    // Paths have a string column, so they go feature by feature.
    {
        OGRLayer *poLayer = nullptr;
        auto poDS = Create("paths", poLayer);
        if (!poDS)
            return false;
        for (const char *pszName :
             {"path", "feature", "part", "ring", "role", "n", "start"})
        {
            OGRFieldDefn oField(pszName,
                                EQUAL(pszName, "role") ? OFTString : OFTInteger);
            if (poLayer->CreateField(&oField) != OGRERR_NONE)
                return false;
        }
        for (size_t i = 0; i < p.path_n.size(); ++i)
        {
            OGRFeature f(poLayer->GetLayerDefn());
            f.SetField(0, static_cast<int>(i));
            f.SetField(1, p.path_feature[i]);
            f.SetField(2, p.path_part[i]);
            f.SetField(3, p.path_ring[i]);
            f.SetField(4, RoleName(p.path_role[i]));
            f.SetField(5, p.path_n[i]);
            f.SetField(6, p.path_start[i]);
            if (poLayer->CreateFeature(&f) != OGRERR_NONE)
                return false;
        }
        if (!Close(std::move(poDS), "paths"))
            return false;
    }

    CPLJSONDocument oDoc;
    auto oRoot = oDoc.GetRoot();
    oRoot.Add("mesh_format", FORMAT_VERSION);
    oRoot.Add("form", poMesh ? "triangles" : "pool");
    oRoot.Add("engine", "gdal-mesh");
    oRoot.Add("vertex_identity", poMesh ? "noded" : "exact_float");
    if (poMesh)
        oRoot.Add("fill_rule", osRule);
    if (dfSnap > 0)
        oRoot.Add("snap", dfSnap);
    oRoot.Add("index_base", 0);
    oRoot.Add("index_type", "int32");
    oRoot.Add("table_format", m_driver->GetDescription());
    CPLJSONArray oLayers;
    for (const auto &osLayer : m_layers)
        oLayers.Add(osLayer);
    oRoot.Add("layers", oLayers);
    CPLJSONArray oLayerFields;
    for (const auto &map : m_fieldMap)
    {
        CPLJSONArray oFields;
        for (int i : map)
            oFields.Add(m_columns[static_cast<size_t>(i)]);
        oLayerFields.Add(oFields);
    }
    oRoot.Add("layer_fields", oLayerFields);
    if (poSRS)
    {
        const char *const apszOptions[] = {"FORMAT=WKT2_2019", nullptr};
        oRoot.Add("crs", poSRS->exportToWkt(apszOptions));
    }
    else
        oRoot.AddNull("crs");
    if (!p.x.empty())
    {
        const auto [x0, x1] = std::minmax_element(p.x.begin(), p.x.end());
        const auto [y0, y1] = std::minmax_element(p.y.begin(), p.y.end());
        CPLJSONArray oExtent;
        for (double v : {*x0, *y0, *x1, *y1})
            oExtent.Add(v);
        oRoot.Add("extent", oExtent);
    }
    CPLJSONObject oCounts;
    auto count = [&oCounts](const char *pszName, int64_t n)
    { oCounts.Add(pszName, static_cast<GInt64>(n)); };
    count("vertices", static_cast<int64_t>(nVertices));
    count("segments", static_cast<int64_t>(p.s0.size()));
    count("edges", static_cast<int64_t>(p.e0.size()));
    count("shared_edges",
          std::count_if(p.count.begin(), p.count.end(),
                        [](int32_t n) { return n > 1; }));
    count("paths", static_cast<int64_t>(p.path_n.size()));
    count("features", m_nFeatures);
    count("zero_length_segments", p.zero_length);
    if (!p.z.empty())
        count("z_conflicts", p.z_conflicts);
    if (!p.m.empty())
        count("m_conflicts", p.m_conflicts);
    if (poMesh)
    {
        count("crossings", static_cast<int64_t>(poMesh->cross_x.size()));
        count("triangles", static_cast<int64_t>(poMesh->Triangles()));
        count("uncovered_triangles",
              std::count(poMesh->tri_set.begin(), poMesh->tri_set.end(), -1));
        count("constraints", static_cast<int64_t>(poMesh->Constraints()));
        count("edge_sources", static_cast<int64_t>(poMesh->src_edge.size()));
        count("sets", poMesh->n_sets);
        count("max_cover", poMesh->max_cover);
        count("inconsistent_edges", poMesh->inconsistent_edges);
    }
    oRoot.Add("counts", oCounts);
    CPLJSONObject oTables, oRefs;
    for (const auto &kv : m_tables)
        oTables.Add(kv.first, kv.second);
    oRoot.Add("tables", oTables);
    std::vector<std::array<const char *, 3>> refs{
             {"segments", "s0", "vertices"},
             {"segments", "s1", "vertices"},
             {"segments", "path", "paths"},
             {"segments", "edge", "edges"},
             {"edges", "e0", "vertices"},
             {"edges", "e1", "vertices"},
             {"paths", "feature", "features"},
             {"paths", "start", "vertices"}};
    if (poMesh)
        refs.insert(refs.end(), {{"triangles", "v0", "vertices"},
                                 {"triangles", "v1", "vertices"},
                                 {"triangles", "v2", "vertices"},
                                 {"constraints", "v0", "vertices"},
                                 {"constraints", "v1", "vertices"},
                                 {"edge_sources", "edge", "constraints"},
                                 {"edge_sources", "segment", "segments"},
                                 {"set_features", "feature", "features"}});
    for (const auto &r : refs)
    {
        auto oTable = oRefs.GetObj(r[0]);
        if (!oTable.IsValid())
        {
            oRefs.Add(r[0], CPLJSONObject());
            oTable = oRefs.GetObj(r[0]);
        }
        oTable.Add(r[1], r[2]);
    }
    oRoot.Add("refs", oRefs);
    if (!m_renamed.empty())
    {
        CPLJSONObject oRenamed;
        for (const auto &kv : m_renamed)
            oRenamed.Add(kv.first, kv.second);
        oRoot.Add("renamed_fields", oRenamed);
    }
    // Written last: a directory without a manifest is not a mesh.
    m_written.push_back(Path(MANIFEST_NAME));
    if (!oDoc.Save(Path(MANIFEST_NAME)))
        return false;
    m_open = false;
    return true;
}

/************************************************************************/
/*                               MeshDir                                */
/************************************************************************/

bool IsMeshDirectory(const std::string &osPath)
{
    VSIStatBufL sStat;
    if (VSIStatL(osPath.c_str(), &sStat) != 0 || !VSI_ISDIR(sStat.st_mode))
        return false;
    const std::string osManifest =
        CPLFormFilenameSafe(osPath.c_str(), MANIFEST_NAME, nullptr);
    if (VSIStatL(osManifest.c_str(), &sStat) != 0)
        return false;
    // Other formats keep a manifest.json too (gdal-burn does).
    CPLErrorStateBackuper oBackuper(CPLQuietErrorHandler);
    CPLJSONDocument oDoc;
    return oDoc.Load(osManifest) &&
           !oDoc.GetRoot().GetString("mesh_format").empty();
}

bool MeshDir::Open(const std::string &osDir)
{
    dir = osDir;
    CPLJSONDocument oDoc;
    const std::string osManifest =
        CPLFormFilenameSafe(osDir.c_str(), MANIFEST_NAME, nullptr);
    if (!oDoc.Load(osManifest))
        return false;
    manifest = oDoc.GetRoot();
    const std::string osVersion = manifest.GetString("mesh_format");
    if (!STARTS_WITH(osVersion.c_str(), "0.1."))
    {
        CPLError(CE_Failure, CPLE_AppDefined,
                 "%s: mesh_format '%s' is not supported (need 0.1)",
                 osManifest.c_str(), osVersion.c_str());
        return false;
    }
    for (const auto &oChild : manifest.GetObj("tables").GetChildren())
    {
        if (!IsPlainFileName(oChild.ToString()))
        {
            CPLError(CE_Failure, CPLE_AppDefined,
                     "%s: table %s is not a file name in this directory",
                     osManifest.c_str(), oChild.GetName().c_str());
            return false;
        }
        tables[oChild.GetName()] = oChild.ToString();
    }
    return true;
}

std::unique_ptr<GDALDataset> MeshDir::OpenTable(const std::string &osName) const
{
    const auto it = tables.find(osName);
    if (it == tables.end())
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s has no table %s", dir.c_str(),
                 osName.c_str());
        return nullptr;
    }
    const std::string osPath =
        CPLFormFilenameSafe(dir.c_str(), it->second.c_str(), nullptr);
    std::unique_ptr<GDALDataset> poDS(GDALDataset::Open(
        osPath.c_str(), GDAL_OF_VECTOR | GDAL_OF_VERBOSE_ERROR));
    if (poDS && poDS->GetLayerCount() != 1)
    {
        CPLError(CE_Failure, CPLE_AppDefined, "%s: expected one layer",
                 osPath.c_str());
        return nullptr;
    }
    return poDS;
}

std::unique_ptr<GDALDataset> MeshDir::OpenVerticesAsPoints() const
{
    auto poTable = OpenTable("vertices");
    if (!poTable)
        return nullptr;
    const auto poDefn = poTable->GetLayer(0)->GetLayerDefn();
    const bool bZ = poDefn->GetFieldIndex("z") >= 0;
    const bool bM = poDefn->GetFieldIndex("m") >= 0;
    const std::string osLayer = poTable->GetLayer(0)->GetName();
    poTable.reset();

    // An OGR VRT makes the points, and turns a spatial filter into a filter
    // on the x and y columns.
    auto element = [](const char *pszName, const std::string &osValue)
    {
        char *pszEscaped = CPLEscapeString(osValue.c_str(), -1, CPLES_XML);
        std::string osXML = std::string("<") + pszName + ">" + pszEscaped +
                            "</" + pszName + ">";
        CPLFree(pszEscaped);
        return osXML;
    };
    std::string osXML =
        "<OGRVRTDataSource><OGRVRTLayer name=\"vertices\">" +
        element("SrcDataSource", CPLFormFilenameSafe(
                                     dir.c_str(),
                                     tables.at("vertices").c_str(), nullptr)) +
        element("SrcLayer", osLayer) +
        element("GeometryType", bZ && bM ? "wkbPointZM"
                                : bZ     ? "wkbPoint25D"
                                : bM     ? "wkbPointM"
                                         : "wkbPoint");
    const std::string osCRS = manifest.GetString("crs");
    if (!osCRS.empty())
        osXML += element("LayerSRS", osCRS);
    osXML += "<GeometryField encoding=\"PointFromColumns\" x=\"x\" y=\"y\"";
    osXML += bZ ? " z=\"z\"" : "";
    osXML += bM ? " m=\"m\"" : "";
    osXML += "/>";
    const auto oExtent = manifest.GetArray("extent");
    if (oExtent.IsValid() && oExtent.Size() == 4)
    {
        const char *const names[] = {"ExtentXMin", "ExtentYMin", "ExtentXMax",
                                     "ExtentYMax"};
        for (int i = 0; i < 4; ++i)
            osXML += element(names[i], CPLSPrintf("%.17g", oExtent[i].ToDouble()));
    }
    osXML += "</OGRVRTLayer></OGRVRTDataSource>";
    const char *const apszDrivers[] = {"OGR_VRT", nullptr};
    return std::unique_ptr<GDALDataset>(
        GDALDataset::Open(osXML.c_str(), GDAL_OF_VECTOR | GDAL_OF_VERBOSE_ERROR,
                          apszDrivers));
}

}  // namespace gdalmesh
