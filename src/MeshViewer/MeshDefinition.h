#pragma once
#include <OpenMesh/Core/Mesh/TriMesh_ArrayKernelT.hh>
#ifdef _DEBUG
#pragma comment(lib, "OpenMeshCored.lib")
#pragma comment(lib, "OpenMeshToolsd.lib")
#else
#pragma comment(lib, "OpenMeshCore.lib")
#pragma comment(lib, "OpenMeshTools.lib")
#endif
struct MeshTraits : public OpenMesh::DefaultTraits
{
	typedef OpenMesh::Vec3d Point;
	typedef OpenMesh::Vec3d Normal;
	typedef OpenMesh::Vec2d TexCoord2D;
	VertexAttributes(OpenMesh::Attributes::Status | OpenMesh::Attributes::Normal);
	FaceAttributes(OpenMesh::Attributes::Status | OpenMesh::Attributes::Normal);
	EdgeAttributes(OpenMesh::Attributes::Status);
	HalfedgeAttributes(OpenMesh::Attributes::Status);
};
typedef OpenMesh::TriMesh_ArrayKernelT<MeshTraits> Mesh;

class MeshTools
{
public:
	static bool ReadMesh(Mesh & mesh, const std::string & filename);
	static bool ReadOBJ(Mesh & mesh, const std::string & filename);
	//static bool ReadOFF(Mesh & mesh, const std::string & filename);
	static bool WriteMesh(const Mesh & mesh, const std::string & filename, const std::streamsize & precision = 6);
	static bool WriteOBJ(const Mesh & mesh, const std::string & filename, const std::streamsize & precision = 6);
	static bool WriteVertexTextutedOBJ(const Mesh& mesh, const std::string& filename, const std::streamsize& precision = 6);
	static bool WriteFaceTextutedOBJ(const Mesh& mesh, const std::string& filename, const std::streamsize& precision = 6);
	static double Area(const Mesh & mesh);
	static double AverageEdgeLength(const Mesh & mesh);
	static bool HasBoundary(const Mesh & mesh);
	static bool HasOneComponent(const Mesh & mesh);
	static int Genus(const Mesh & mesh);
	static void BoundingBox(const Mesh & mesh, Mesh::Point & bmax, Mesh::Point & bmin);
	static void Reassign(const Mesh & mesh1, Mesh & mesh2);
	static std::vector<std::vector<int>> getAllBorders(const Mesh& mesh);//vertices id
};

bool is_flip_ok_openmesh(Mesh::EdgeHandle& eh, Mesh& mesh_);
bool flip_openmesh(Mesh::EdgeHandle& eh, Mesh& mesh_);

bool check_in_triangle_face(const std::vector<OpenMesh::Vec3d>& tri, const OpenMesh::Vec3d& p);
bool baryCoord(const OpenMesh::Vec3d& _p, const OpenMesh::Vec3d& _u, const OpenMesh::Vec3d& _v, const OpenMesh::Vec3d& _w, OpenMesh::Vec3d& _result);

void compute_point_area(Mesh* mesh_, std::vector<std::map<int, double>>& cornerArea, std::vector<double>& pointArea, bool use_np = false);

void rot_coord_sys(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v,
	const OpenMesh::Vec3d& new_norm,
	OpenMesh::Vec3d& new_u, OpenMesh::Vec3d& new_v);

void proj_curv(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v,
	double old_ku, double old_kuv, double old_kv,
	const OpenMesh::Vec3d& new_u, const OpenMesh::Vec3d& new_v,
	double& new_ku, double& new_kuv, double& new_kv);

// Given a curvature tensor, find principal directions and curvatures
// Makes sure that pdir1 and pdir2 are perpendicular to normal
void diagonalize_curv(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v,
	double ku, double kuv, double kv,
	const OpenMesh::Vec3d& new_norm,
	OpenMesh::Vec3d& pdir1, OpenMesh::Vec3d& pdir2, double& vk1, double& vk2);

void compute_principal_curvature(Mesh* mesh_,
	std::vector<double>& K1, std::vector<double>& K2,
	std::vector<OpenMesh::Vec3d>& dir1, std::vector<OpenMesh::Vec3d>& dir2);
