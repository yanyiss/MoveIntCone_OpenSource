#include <OpenMesh/Core/IO/MeshIO.hh>
#include "MeshDefinition.h"
#include <queue>
#include <iostream>
#include <fstream>
#include <cctype>

bool MeshTools::ReadMesh(Mesh & mesh, const std::string & filename)
{
	std::string path(".");
	auto slash = filename.find_last_of('/');
	auto backslash = filename.find_last_of('\\');
	if (slash != std::string::npos && backslash != std::string::npos)
	{
		slash = slash > backslash ? slash : backslash;
		path = filename.substr(0, slash);
	}
	else if (backslash != std::string::npos)
	{
		slash = backslash;
		path = filename.substr(0, slash);
	}
	else if (slash != std::string::npos)
	{
		path = filename.substr(0, slash);
	}

	std::string basename = filename.substr(slash + 1);
	auto point = basename.find_last_of('.');
	std::string ext("obj");
	if (point != std::string::npos)
	{
		ext = basename.substr(point + 1);
		basename = basename.substr(0, point);
	}
	std::transform(ext.begin(), ext.end(), ext.begin(), std::tolower);
	if (ext == "obj")
	{
		return ReadOBJ(mesh, path + "/" + basename + "." + ext);
	}
	else
	{
		//std::cout << "Error: the file extension " << ext << " is not supported." << std::endl;
		return OpenMesh::IO::read_mesh(mesh, filename);
	}
}

bool MeshTools::ReadOBJ(Mesh & mesh, const std::string & filename)
{
	std::ifstream ifs(filename);
	if (!ifs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename << std::endl;
		return false;
	}
	std::string line;
	std::string keyWrd;
	Mesh::Point::value_type x, y, z;
	std::vector<Mesh::VertexHandle> vertexHandles;
	std::stringstream stream, lineData, tmp;

	// pass 1: read vertices
	while (ifs && !ifs.eof())
	{
		std::getline(ifs, line);
		if (ifs.bad())
		{
			std::cerr << "  Warning! Could not read file properly!\n";
			return false;
		}

		// Trim Both leading and trailing spaces
		auto start = line.find_first_not_of(" \t\r\n");
		auto end = line.find_last_not_of(" \t\r\n");
		if ((std::string::npos == start) || (std::string::npos == end))
			line = "";
		else
			line = line.substr(start, end - start + 1);

		if (line.size() == 0 || line[0] == '#' || isspace(line[0]))
		{
			continue;
		}
		stream.str(line);
		stream.clear();
		stream >> keyWrd;
		if (keyWrd == "v")
		{
			stream >> x >> y >> z;
			if (!stream.fail())
			{
				vertexHandles.push_back(mesh.add_vertex(Mesh::Point(x, y, z)));
			}
		}
	}

	// reset stream for second pass
	ifs.clear();
	ifs.seekg(0, std::ios::beg);

	int nCurrentPositions = 0;

	// pass 2: read faces
	while (ifs && !ifs.eof())
	{
		std::getline(ifs, line);
		if (ifs.bad())
		{
			std::cerr << "  Warning! Could not read file properly!\n";
			return false;
		}

		// Trim Both leading and trailing spaces
		auto start = line.find_first_not_of(" \t\r\n");
		auto end = line.find_last_not_of(" \t\r\n");
		line = ((std::string::npos == start) || (std::string::npos == end)) ? "" : line.substr(start, end - start + 1);

		// comment
		if (line.size() == 0 || line[0] == '#' || isspace(line[0]))
		{
			continue;
		}

		stream.str(line);
		stream.clear();
		stream >> keyWrd;

		// track current number of parsed vertex attributes,
		// to allow for OBJs negative indices
		if (keyWrd == "v")
		{
			++nCurrentPositions;
		}

		// faces
		else if (keyWrd == "f")
		{
			int value;

			// read full line after detecting a face
			std::string faceLine;
			std::getline(stream, faceLine);
			lineData.str(faceLine);
			lineData.clear();

			Mesh::FaceHandle fh;
			std::vector<Mesh::VertexHandle> faceVertices;

			// work on the line until nothing left to read
			while (!lineData.eof())
			{
				// read one block from the line ( vertex/texCoord/normal )
				std::string vertex;
				lineData >> vertex;

				//get the component (vertex/texCoord/normal)
				size_t found = vertex.find("/");

				// parts are seperated by '/' So if no '/' found its the last component
				if (found != std::string::npos)
				{
					// read the index value
					tmp.str(vertex.substr(0, found));
					tmp.clear();

					// If we get an empty string this property is undefined in the file
					if (vertex.substr(0, found).empty())
					{
						continue;
					}

					// Read current value
					tmp >> value;
				}
				else
				{
					// last component of the vertex, read it.
					tmp.str(vertex);
					tmp.clear();
					tmp >> value;

					// Nothing to read here ( garbage at end of line )
					if (tmp.fail())
					{
						continue;
					}
				}

				if (value < 0) {
					// Calculation of index :
					// -1 is the last vertex in the list
					// As obj counts from 1 and not zero add +1
					value = nCurrentPositions + value + 1;
				}
				// Obj counts from 1 and not zero .. array counts from zero therefore -1
				faceVertices.push_back(Mesh::VertexHandle(value - 1));
			}

			// note that add_face can possibly triangulate the faces, which is why we have to
			// store the current number of faces first
			size_t n_faces = mesh.n_faces();
			auto endIter = faceVertices.end();
			for (auto iter = faceVertices.begin(); iter != endIter; ++iter)
			{
				endIter = std::remove(iter + 1, endIter, *(iter));
			}
			faceVertices.erase(endIter, faceVertices.end());

			//A minimum of three vertices are required.
			if (faceVertices.size() > 2)
			{
				fh = mesh.add_face(faceVertices);
			}
			std::vector<Mesh::FaceHandle> newfaces;
			for (size_t i = 0; i < mesh.n_faces() - n_faces; ++i)
			{
				newfaces.push_back(Mesh::FaceHandle(int(n_faces + i)));
			}
		}
	}
	ifs.close();
	return true;
}

bool MeshTools::WriteMesh(const Mesh & mesh, const std::string & filename, const std::streamsize & precision)
{
	std::string path(".");
	auto slash = filename.find_last_of('/');
	auto backslash = filename.find_last_of('\\');
	if (slash != std::string::npos && backslash != std::string::npos)
	{
		slash = slash > backslash ? slash : backslash;
		path = filename.substr(0, slash);
	}
	else if (backslash != std::string::npos)
	{
		slash = backslash;
		path = filename.substr(0, slash);
	}
	else if (slash != std::string::npos)
	{
		path = filename.substr(0, slash);
	}

	std::string basename = filename.substr(slash + 1);
	auto point = basename.find_last_of('.');
	std::string ext("obj");
	if (point != std::string::npos)
	{
		ext = basename.substr(point + 1);
		basename = basename.substr(0, point);
	}
	std::transform(ext.begin(), ext.end(), ext.begin(), std::tolower);
	if (ext == "obj")
	{
		if (mesh.has_halfedge_texcoords2D())
			return WriteFaceTextutedOBJ(mesh, path + "/" + basename + "." + ext, precision);
		if (mesh.has_vertex_texcoords2D())
			return WriteVertexTextutedOBJ(mesh, path + "/" + basename + "." + ext, precision);
		return WriteOBJ(mesh, path + "/" + basename + "." + ext, precision);
	}
	else
	{
		//std::cout << "Error: the file extension " << ext << " is not supported." << std::endl;
		return OpenMesh::IO::write_mesh(mesh, filename, OpenMesh::IO::Options::Default, precision);
	}
}

bool MeshTools::WriteOBJ(const Mesh & mesh, const std::string & filename, const std::streamsize & precision)
{
	std::ofstream ofs(filename);
	if (!ofs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename << std::endl;
		return false;
	}
	ofs.precision(precision);
	for (const auto& vh : mesh.vertices())
	{
		ofs << "v " << mesh.point(vh) << std::endl;
	}
	for (const auto& fh : mesh.faces())
	{
		ofs << "f";
		for (const auto& fvh : mesh.fv_range(fh))
		{
			ofs << " " << fvh.idx() + 1;
		}
		ofs << std::endl;
	}
	ofs.close();
	return true;
}

bool MeshTools::WriteVertexTextutedOBJ(const Mesh& mesh, const std::string& filename, const std::streamsize& precision)
{
	if (!mesh.has_vertex_texcoords2D()) return false;
	std::ofstream ofs(filename);
	if (!ofs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename << std::endl;
		return false;
	}
	size_t sp = filename.find_last_of('/') + 1;
	std::string filepath = filename.substr(0, sp);
	std::string basename = filename.substr(sp);
	ofs << "mtllib " + basename + ".mtl\n\n";
	ofs.precision(precision);
	for (const auto& vh : mesh.vertices())
	{
		ofs << "v " << mesh.point(vh) << std::endl;
		ofs << "vt " << mesh.texcoord2D(vh) << std::endl;
	}
	for (const auto& fh : mesh.faces())
	{
		ofs << "f";
		for (const auto& fvh : mesh.fv_range(fh))
		{
			ofs << " " << fvh.idx() + 1 << "/" << fvh.idx() + 1;
		}
		ofs << std::endl;
	}
	ofs.close();

	ofs.open(filename + ".mtl");
	if (!ofs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename + ".mtl" << std::endl;
		return false;
	}

	ofs << "newmtl material_0\n";
	ofs << "Ka 0.200000 0.200000 0.200000\n";
	ofs << "Kd 1.000000 1.000000 1.000000\n";
	ofs << "Ks 1.000000 1.000000 1.000000\n";
	ofs << "Tr 0.000000\n";
	ofs << "illum 2\n";
	ofs << "Ns 0.000000\n";
	ofs << "map_Kd tex.bmp\n";

	ofs.close();

	return true;
}

bool MeshTools::WriteFaceTextutedOBJ(const Mesh& mesh, const std::string& filename, const std::streamsize& precision)
{
	if (!mesh.has_halfedge_texcoords2D()) return false;
	std::ofstream ofs(filename);
	if (!ofs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename << std::endl;
		return false;
	}
	size_t sp = filename.find_last_of('/') + 1;
	std::string filepath = filename.substr(0, sp);
	std::string basename = filename.substr(sp);
	ofs << "mtllib " + basename + ".mtl\n\n";
	ofs.precision(precision);
	for (const auto& vh : mesh.vertices())
	{
		ofs << "v " << mesh.point(vh) << std::endl;
	}
	for (const auto& hh : mesh.halfedges())
	{
		ofs << "vt " << mesh.texcoord2D(hh) << std::endl;
	}
	for (const auto& fh : mesh.faces())
	{
		ofs << "f";
		for (const auto& fhh : mesh.fh_range(fh))
		{
			ofs << " " << mesh.to_vertex_handle(fhh).idx() + 1 << "/" << fhh.idx() + 1;
		}
		ofs << std::endl;
	}
	ofs.close();

	ofs.open(filename + ".mtl");
	if (!ofs.is_open())
	{
		std::cerr << "Error: cannot open file " << filename + ".mtl" << std::endl;
		return false;
	}

	ofs << "newmtl material_0\n";
	ofs << "Ka 0.200000 0.200000 0.200000\n";
	ofs << "Kd 1.000000 1.000000 1.000000\n";
	ofs << "Ks 1.000000 1.000000 1.000000\n";
	ofs << "Tr 0.000000\n";
	ofs << "illum 2\n";
	ofs << "Ns 0.000000\n";
	ofs << "map_Kd tex.bmp\n";

	ofs.close();

	return true;
}

double MeshTools::Area(const Mesh & mesh)
{
	double area = 0.0;
	for (const auto & f : mesh.faces())
	{
		auto heh = mesh.halfedge_handle(f);
		const auto & p0 = mesh.point(mesh.from_vertex_handle(heh));
		const auto & p1 = mesh.point(mesh.to_vertex_handle(heh));
		const auto & p2 = mesh.point(mesh.to_vertex_handle(mesh.next_halfedge_handle(heh)));
		area += 0.5 * ((p1 - p0) % (p2 - p0)).norm();
	}
	return area;
}

double MeshTools::AverageEdgeLength(const Mesh & mesh)
{
	if (mesh.edges_empty()) return 0.0;
	double l = 0.0;
	for (const auto & eh : mesh.edges())
	{
		l += mesh.calc_edge_length(eh);
	}
	l /= mesh.n_edges();
	return l;
}

bool MeshTools::HasBoundary(const Mesh & mesh)
{
	if (mesh.halfedges_empty()) return false;
	for (const auto & heh : mesh.halfedges())
	{
		if (mesh.is_boundary(heh))
		{
			return true;
		}
	}
	return false;
}

bool MeshTools::HasOneComponent(const Mesh & mesh)
{
	if (mesh.faces_empty()) return false;
	std::vector<int> visit(mesh.n_faces(), 0);
	visit[0] = 1;
	std::queue<int> q;
	q.push(0);
	while (!q.empty())
	{
		int fid = q.front();
		q.pop();
		for (const auto & ffh : mesh.ff_range(mesh.face_handle(fid)))
		{
			if (!visit[ffh.idx()])
			{
				visit[ffh.idx()] = 1;
				q.push(ffh.idx());
			}
		}
	}
	for (const auto & v : visit)
	{
		if (!v)
		{
			return false;
		}
	}
	return true;
}

int MeshTools::Genus(const Mesh & mesh)
{
	if (HasBoundary(mesh) || !HasOneComponent(mesh)) return -1;
	return 1 - ((int)mesh.n_vertices() + (int)mesh.n_faces() - (int)mesh.n_edges()) / 2;
}

void MeshTools::BoundingBox(const Mesh & mesh, Mesh::Point & bmax, Mesh::Point & bmin)
{
	if (mesh.vertices_empty()) return;
	bmax = bmin = mesh.point(*mesh.vertices_begin());
	for (const auto vh : mesh.vertices())
	{
		bmax.maximize(mesh.point(vh));
		bmin.minimize(mesh.point(vh));
	}
}

// This function should be used after collapse or split, since the indices of
//   edges may be changed after a local modification. By using this function,
//   the indices of edges are the same as a mesh loaded from obj files.
void MeshTools::Reassign(const Mesh & mesh1, Mesh & mesh2)
{
	mesh2.clear();
	for (const auto & vh : mesh1.vertices())
	{
		mesh2.add_vertex(mesh1.point(vh));
	}
	for (const auto & fh : mesh1.faces())
	{
		std::vector<Mesh::VertexHandle> vhs;
		for (const auto & fvh : mesh1.fv_range(fh))
		{
			vhs.push_back(mesh2.vertex_handle(fvh.idx()));
		}
		mesh2.add_face(vhs);
	}
}

#include <unordered_set>
std::vector<std::vector<int>> MeshTools::getAllBorders(const Mesh& mesh)
{
	int count = 0;
	for (auto v : mesh.vertices())
	{
		if (v.is_boundary())
		{
			++count;
		}
	}
	std::cout << count << std::endl;

	std::vector<std::vector<int>> boundaries;
	std::vector<int> flag(mesh.n_halfedges(), 0);
	for (auto h : mesh.halfedges())
	{
		if (!h.is_boundary() || flag[h.idx()] == 1)
		{
			continue;
		}
		auto hitr = h;
		std::vector<int> bv;
		do
		{
			bv.push_back(hitr.from().idx());
			flag[hitr.idx()] = 1;
			hitr = hitr.next();
			flag[hitr.idx()] = 1;
		} while (hitr.idx() != h.idx());
		boundaries.push_back(std::move(bv));
	}
	bool f = HasOneComponent(mesh);
	return boundaries;
}

bool is_flip_ok_openmesh(Mesh::EdgeHandle& eh, Mesh& mesh_)
{
	// boundary edges cannot be flipped
	if (mesh_.is_boundary(eh)) return false;

	Mesh::HalfedgeHandle hh = mesh_.halfedge_handle(eh, 0);
	Mesh::HalfedgeHandle oh = mesh_.halfedge_handle(eh, 1);

	// check if the flipped edge is already present
	// in the mesh

	Mesh::VertexHandle ah = mesh_.to_vertex_handle(mesh_.next_halfedge_handle(hh));
	Mesh::VertexHandle bh = mesh_.to_vertex_handle(mesh_.next_halfedge_handle(oh));

	if (ah == bh)   // this is generally a bad sign !!!
		return false;

	for (Mesh::ConstVertexVertexIter vvi = mesh_.vv_iter(ah); vvi; ++vvi)
		if (vvi.handle() == bh)
			return false;

	return true;
}
bool flip_openmesh(Mesh::EdgeHandle& eh, Mesh& mesh_)
{
	// CAUTION : Flipping a halfedge may result in
	// a non-manifold mesh, hence check for yourself
	// whether this operation is allowed or not!
	if (!is_flip_ok_openmesh(eh, mesh_))
		return false;//let's make it sure it is actually checked
	//assert( is_flip_ok_openmesh(eh, mesh_ ) );

	Mesh::HalfedgeHandle a0 = mesh_.halfedge_handle(eh, 0);
	Mesh::HalfedgeHandle b0 = mesh_.halfedge_handle(eh, 1);

	Mesh::HalfedgeHandle a1 = mesh_.next_halfedge_handle(a0);
	Mesh::HalfedgeHandle a2 = mesh_.next_halfedge_handle(a1);

	Mesh::HalfedgeHandle b1 = mesh_.next_halfedge_handle(b0);
	Mesh::HalfedgeHandle b2 = mesh_.next_halfedge_handle(b1);

	Mesh::VertexHandle   va0 = mesh_.to_vertex_handle(a0);
	Mesh::VertexHandle   va1 = mesh_.to_vertex_handle(a1);

	Mesh::VertexHandle   vb0 = mesh_.to_vertex_handle(b0);
	Mesh::VertexHandle   vb1 = mesh_.to_vertex_handle(b1);

	Mesh::FaceHandle     fa = mesh_.face_handle(a0);
	Mesh::FaceHandle     fb = mesh_.face_handle(b0);

	mesh_.set_vertex_handle(a0, va1);
	mesh_.set_vertex_handle(b0, vb1);

	mesh_.set_next_halfedge_handle(a0, a2);
	mesh_.set_next_halfedge_handle(a2, b1);
	mesh_.set_next_halfedge_handle(b1, a0);

	mesh_.set_next_halfedge_handle(b0, b2);
	mesh_.set_next_halfedge_handle(b2, a1);
	mesh_.set_next_halfedge_handle(a1, b0);

	mesh_.set_face_handle(a1, fb);
	mesh_.set_face_handle(b1, fa);

	mesh_.set_halfedge_handle(fa, a0);
	mesh_.set_halfedge_handle(fb, b0);

	if (mesh_.halfedge_handle(va0) == b0)
		mesh_.set_halfedge_handle(va0, a1);
	if (mesh_.halfedge_handle(vb0) == a0)
		mesh_.set_halfedge_handle(vb0, b1);

	return true;
}

bool check_in_triangle_face(const std::vector<OpenMesh::Vec3d>& tri, const OpenMesh::Vec3d& p)
{
	OpenMesh::Vec3d v1 = tri[1] - tri[0]; OpenMesh::Vec3d v2 = tri[2] - tri[0];
	OpenMesh::Vec3d n = OpenMesh::cross(v1, v2);
	double face_area = n.norm(); n.normalize(); double all_area = 0;
	for (unsigned i = 0; i < tri.size(); ++i)
	{
		unsigned next_i = (i + 1) % tri.size(); unsigned prev_i = (i + tri.size() - 1) % tri.size();
		v1 = tri[next_i] - p; v2 = tri[prev_i] - p;
		double area = OpenMesh::dot(OpenMesh::cross(v1, v2), n); all_area += area;
		if (area < 0)
		{
			return false;
		}
	}
	if (std::abs(all_area - face_area) < 1e-8) { return true; }
	else { return false; }
}

bool baryCoord(const OpenMesh::Vec3d& _p, const OpenMesh::Vec3d& _u, const OpenMesh::Vec3d& _v, const OpenMesh::Vec3d& _w, OpenMesh::Vec3d& _result)
{
	Mesh::Point  vu = _v - _u, wu = _w - _u, pu = _p - _u;

	// find largest absolute coodinate of normal
	Mesh::Scalar nx = vu[1] * wu[2] - vu[2] * wu[1],
		ny = vu[2] * wu[0] - vu[0] * wu[2],
		nz = vu[0] * wu[1] - vu[1] * wu[0],
		ax = fabs(nx),
		ay = fabs(ny),
		az = fabs(nz);


	unsigned char max_coord;

	if (ax > ay)
	{
		if (ax > az)
		{
			max_coord = 0;
		}
		else
		{
			max_coord = 2;
		}
	}
	else
	{
		if (ay > az)
		{
			max_coord = 1;
		}
		else
		{
			max_coord = 2;
		}
	}


	// solve 2D problem
	switch (max_coord)
	{
	case 0:
	{
		if (1.0 + ax == 1.0) return false;
		_result[1] = 1.0 + (pu[1] * wu[2] - pu[2] * wu[1]) / nx - 1.0;
		_result[2] = 1.0 + (vu[1] * pu[2] - vu[2] * pu[1]) / nx - 1.0;
		_result[0] = 1.0 - _result[1] - _result[2];
	}
	break;

	case 1:
	{
		if (1.0 + ay == 1.0) return false;
		_result[1] = 1.0 + (pu[2] * wu[0] - pu[0] * wu[2]) / ny - 1.0;
		_result[2] = 1.0 + (vu[2] * pu[0] - vu[0] * pu[2]) / ny - 1.0;
		_result[0] = 1.0 - _result[1] - _result[2];
	}
	break;

	case 2:
	{
		if (1.0 + az == 1.0) return false;
		_result[1] = 1.0 + (pu[0] * wu[1] - pu[1] * wu[0]) / nz - 1.0;
		_result[2] = 1.0 + (vu[0] * pu[1] - vu[1] * pu[0]) / nz - 1.0;
		_result[0] = 1.0 - _result[1] - _result[2];
	}
	break;
	}

	return true;
}

void compute_point_area(Mesh* mesh_, std::vector<std::map<int, double>>& cornerArea, std::vector<double>& pointArea, bool use_np){}

void rot_coord_sys(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v, const OpenMesh::Vec3d& new_norm, OpenMesh::Vec3d& new_u, OpenMesh::Vec3d& new_v)
{
	new_u = old_u;
	new_v = old_v;
	OpenMesh::Vec3d old_norm = OpenMesh::cross(old_u, old_v);
	double ndot = OpenMesh::dot(old_norm, new_norm);
	if (ndot <= -1.0)
	{
		new_u = -new_u;
		new_v = -new_v;
		return;
	}
	OpenMesh::Vec3d perp_old = new_norm - ndot * old_norm;
	OpenMesh::Vec3d dperp = 1.0f / (1 + ndot) * (old_norm + new_norm);
	new_u -= dperp * OpenMesh::dot(new_u, perp_old);
	new_v -= dperp * OpenMesh::dot(new_v, perp_old);
}

void proj_curv(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v, double old_ku, double old_kuv, double old_kv, const OpenMesh::Vec3d& new_u, const OpenMesh::Vec3d& new_v, double& new_ku, double& new_kuv, double& new_kv)
{
	OpenMesh::Vec3d r_new_u; OpenMesh::Vec3d r_new_v;
	rot_coord_sys(new_u, new_v, OpenMesh::cross(old_u, old_v), r_new_u, r_new_v);

	double u1 = OpenMesh::dot(r_new_u, old_u);
	double v1 = OpenMesh::dot(r_new_u, old_v);
	double u2 = OpenMesh::dot(r_new_v, old_u);
	double v2 = OpenMesh::dot(r_new_v, old_v);
	new_ku = old_ku * u1 * u1 + old_kuv * (2.0f * u1 * v1) + old_kv * v1 * v1;
	new_kuv = old_ku * u1 * u2 + old_kuv * (u1 * v2 + u2 * v1) + old_kv * v1 * v2;
	new_kv = old_ku * u2 * u2 + old_kuv * (2.0f * u2 * v2) + old_kv * v2 * v2;
}

void diagonalize_curv(const OpenMesh::Vec3d& old_u, const OpenMesh::Vec3d& old_v, double ku, double kuv, double kv, const OpenMesh::Vec3d& new_norm, OpenMesh::Vec3d& pdir1, OpenMesh::Vec3d& pdir2, double& vk1, double& vk2)
{
	OpenMesh::Vec3d r_old_u, r_old_v;
	rot_coord_sys(old_u, old_v, new_norm, r_old_u, r_old_v);

	double c = 1.0, s = 0.0, tt = 0.0;
	if (kuv != 0.0)
	{
		// Jacobi rotation to diagonalize
		double h = 0.5 * (kv - ku) / kuv;
		tt = (h < 0.0) ?
			1.0 / (h - std::sqrt(1.0 + h * h)) :
			1.0 / (h + std::sqrt(1.0 + h * h));
		c = 1.0 / std::sqrt(1.0 + tt * tt);
		s = tt * c;
	}

	vk1 = ku - tt * kuv;
	vk2 = kv + tt * kuv;

	if (std::abs(vk1) >= std::abs(vk2))
	{
		pdir1 = c * r_old_u - s * r_old_v;
	}
	else
	{
		std::swap(vk1, vk2);
		pdir1 = s * r_old_u + c * r_old_v;
	}
	pdir2 = OpenMesh::cross(new_norm, pdir1);
}

void compute_principal_curvature(Mesh* mesh_,
	std::vector<double>& K1, std::vector<double>& K2,
	std::vector<OpenMesh::Vec3d>& dir1, std::vector<OpenMesh::Vec3d>& dir2){}
