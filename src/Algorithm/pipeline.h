#pragma once
#include "..\src\Toolbox\dprint.h"
#include "Types.h"
#include "..\src\MeshViewer\MeshDefinition.h"
#include "..\src\Toolbox\filesOperator.h"
#include "..\src\Toolbox\mathFunctions.h"
#include "MeshTopo.h"
#include "MeshLaplace.h"
#include "cholmod.h"
#include "gurobi_c++.h"
#include "ConeOptimization.h"
#include "cholesky_update_info.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/Cholesky>
#include <unordered_map>
#include <chrono>
#include <queue>
#include "json/include/nlohmann/json.hpp"
using json = nlohmann::json;
#define bcodes 1
namespace MoveIntCones
{
	using namespace Eigen;
	enum updateStatus { no_cone, adding, moving, removing };
	class ConeManager
	{
	public:
		ConeManager() {}
		ConeManager(int vN) { remove_flag.assign(vN, 0); }
		~ConeManager() {}
	public:
		//std::vector<std::pair<updateStatus, std::vector<int>>> coneHistory;
		//std::set<int> last_removed;
		std::vector<int> remove_flag;
		bool if_remove_repeatedly(int coneId);
		void clear() { remove_flag.assign(remove_flag.size(), 1); }
		//void emplace_back(updateStatus us, std::vector<int>& cl);
	};

	class AddConeHelper
	{
	public:
		AddConeHelper() {}
		~AddConeHelper() {}
	public:
		double target_distortion = 0;
		int gurobi_MaxVarNum = 0;
		struct add_info
		{
			add_info(double current_distortion_, int coneListNum_) :
				current_distortion(current_distortion_), coneListNum(coneListNum_){}
			double current_distortion;
			int coneListNum;
		};
		std::vector<add_info> info;
		int recommend_addConeNum();
		void emplace_back_info(double current_distortion_, int coneListNum_)
		{
			info.emplace_back(current_distortion_, coneListNum_);
		}
	};

	class EnergyCof
	{
	public:
		EnergyCof() {}
		virtual ~EnergyCof(){}
	public:
		int varN = -1, hN = -1, special_v = -1;
		ColMajorSparseMatrix A;
		VectorXd origin_alpha, alpha, I;
		MatrixXd beta, gamma, gamma2;
		timeRecorder* tr;

		double constCof = 0;

		VectorXd kCof;
		VectorXd hCof;
		double cCof = 0;

		MatrixXd kCofh;
		VectorXd hCofc;
		VectorXd cCofk;

		MatrixXd kCofk;
		MatrixXd hCofh;
		double cCofc = 0;

	public:
		virtual void initialize(cholmod_factor* laplacian_factor_, cholmod_common* cm_,
			cholmod_dense* gauss, cholmod_dense* area_, int varN_, int special_v_, timeRecorder& tr_){}
		virtual void initialize(Eigen::SparseLU<ColMajorSparseMatrix>& laplacian_factor_, std::vector<int> vertex2var_,
			std::tuple<VectorXd, MatrixXd, MatrixXd, ColMajorSparseMatrix, ColMajorSparseMatrix, ColMajorSparseMatrix> &cofInfo,
			int varN_, int gN_, int special_v_, bool eliminate_h_, timeRecorder& tr_) {}
		virtual void update(std::vector<int>& fixed, std::vector<int>& variable, std::vector<int>& integers) {}
		virtual void update(std::vector<int>& all, std::vector<int>& integers, VectorXi& seamIntegers) {}
		virtual double calcEnergy(double& free_c, VectorXd& h) { return 0.0; }
	};

	class ZeroEnergyCof :public EnergyCof
	{
	public:
		ZeroEnergyCof() {}
		~ZeroEnergyCof() override {
			for (int i = 0; i < varN; ++i)
			{
				if (solution_collection[i])
				{
					cholmod_free_dense(&solution_collection[i], cm);
				}
			}
		}
	public:
		cholmod_factor* laplacian_factor = nullptr;// the factorization of modified laplacian L_0
		std::vector<cholmod_dense*> solution_collection;
		cholmod_common* cm = nullptr;
		VectorXd area;
		bool has_boundary = false;
		void initialize(cholmod_factor* laplacian_factor_, cholmod_common* cm_, 
			cholmod_dense* gauss_, cholmod_dense* area_, int varN_, int special_v_, timeRecorder& tr_) override;
		void initialize(Eigen::SparseLU<ColMajorSparseMatrix>& laplacian_factor_, std::vector<int> vertex2var_,
			std::tuple<VectorXd, MatrixXd, MatrixXd, ColMajorSparseMatrix, ColMajorSparseMatrix, ColMajorSparseMatrix> &cofInfo,
			int varN_, int gN_, int special_v_, bool eliminate_h_, timeRecorder& tr_) override {}
		void solve_unit(std::vector<int>& ids);
		void update(std::vector<int>& fixed, std::vector<int>& variable, std::vector<int>& integers) override;
		void update(std::vector<int>& all, std::vector<int>& integers, VectorXi &seamIntegers) override;
		double calcEnergy(double &free_c, VectorXd &h) override;
	};

	class IntConesMover 
	{
	public:
		explicit IntConesMover(){}
		virtual ~IntConesMover() { }


	public:
		Mesh mesh;
		std::string global_dir = "";
		std::string obj_name = "";
		std::string ht_file = "";
		bool is_highgenus = false;
		int iteration_times = 10;
		int time_limit = 0;
		int current_iteration_times = 0;
		double move_para = 0.5;
		bool use_signals = false;
		bool gurobi_log = false;
		bool iteration_info = false;
		int initial_cone_method = 0;
		int add_cone_method = 1;
		bool eliminate_h = false;
		std::pair<int, int> integer_bound = std::pair<int, int>(-1, 1);
		double pair_maxdist_ratio = -1;
		double remove_distortionUp_threshold = 0.0;
		double remove_threshold_decreasing_rate = 0.0;
		double cone_num_penalty = 0.0;
		int gurobi_MaxVarNum = INT_MAX;
		int initConesNum = 3;
		int jump_remove_frequency = -1, remove_iteration = 0;
		double lambda = 1;
		timeRecorder timeFunc;
		ConeManager coneManager; 
		json input_parameters;

		//VectorXd area;
		//VectorXd gauss_curvature;
		std::vector<double> vector_gauss_curvature;
		std::vector<double> vector_area;
		std::vector<int> boundary_flag;
		std::vector<int> boundary_vertices;
		bool has_boundary = false;
		VectorXd u;
		VectorXd h;
		VectorXd deltah;
		std::vector<double> gradientK;
		double current_distortion = DBL_MAX;
		double current_energy = DBL_MAX;
		double prev_energy = DBL_MAX;
		double target_distortion = 0;
		std::vector<int> curvature_rank_id;

		std::vector<int> coneStatus;
		std::vector<int> coneList;
		std::vector<int> coneInteger;
		std::vector<int> now_nozero_cone, prev_nozero_cone;
		int add_cone_iteration_times = 0;
		VectorXi seamInt;
		EnergyCof* energycof = nullptr;
		AddConeHelper ach;

		std::vector<GraphList> max_list;
		double free_c = DBL_MAX;
		//std::vector<double> k;
		int ksum = 0;
		int cone_num = 0;
		int vN = 0;
		int gN = 0;
		int special_v = -1;
		bool is_add_zero = false;
		std::vector<int> restricted_vertices;
		std::vector<int> boundary_2ring_flag;
		bool is_restricted(int id)
		{
			for (auto vid : restricted_vertices)
			{
				if (id == vid)
				{
					return true;
				}
			}
			if (mesh.is_boundary(mesh.vertex_handle(id)))
			{
				return true;
			}
			/*if (boundary_2ring_flag[id])
			{
				return true;
			}*/
			return false;
		}

		inline void setEntryZero(cholmod_dense** vec)
		{
			auto x = (double*)(*vec)->x;
#if bcodes
			if (has_boundary)
			{
				std::for_each(boundary_vertices.begin(), boundary_vertices.end(),
					[&](int id) {x[id] = 0; });
			}
			else
			{
				x[special_v] = 0;
			}
#else
			x[special_v] = 0;
#endif
		};

		int non_zero_cones()
		{
			int sum = 0;
			for (auto cid : coneList)
			{
				if (coneInteger[cid] != 0)
				{
					++sum;
				}
			}
			return sum;
		}

		//Eigen::SimplicialLDLT<ColMajorSparseMatrix> lap_solver;
		Eigen::MatrixXd eigen_laplacian;
		//int* ci = nullptr, * cj = nullptr, * cid = nullptr, * cjd = nullptr;
		//double* cx = nullptr, * cxd = nullptr;
		cholmod_common common, * cm = nullptr;
		cholmod_sparse* laplacian = nullptr;
		cholmod_dense* gauss_curvature = nullptr, *area = nullptr;
		cholmod_factor* laplacian_factor = nullptr;// the factorization of modified laplacian: L_0
		cholmod_factor* cholesky_laplacian_factor = nullptr;// the factorization Laplacian that needs Cholesky update
		std::vector<std::map<int, double>> lap_map;

		double cholmod_updown_time = 0;
		double quad_energy = 0;

		cholesky_update_info cholesky_info;
		updateStatus updateStat = no_cone;

		void readmesh(std::string objPath)
		{
			std::cout << "load mesh from " << objPath << std::endl;
			if (!MeshTools::ReadMesh(mesh, objPath))
			{
				std::cout << "load failed!\n";
				exit(EXIT_FAILURE);
			}
		}
		void setFromJSON(json config)
		{
			input_parameters = config;
			global_dir = config["file"]["global_dir"].get<std::string>();
			obj_name = config["file"]["obj_name"].get<std::string>();
			ht_file = config["file"]["ht_file"].get<std::string>();
			is_highgenus = config["file"]["is_highgenus"].get<bool>();
			iteration_times = config["parameters"]["iteration_times"].get<int>();
			time_limit = config["parameters"]["time_limit"].get<int>();
			target_distortion = config["parameters"]["target_distortion"].get<double>();
			move_para = config["parameters"]["move_para"].get<double>();
			lambda = config["parameters"]["lambda"].get<double>();
			auto ib = config["parameters"]["integer_bound"].get<std::vector<int>>();
			integer_bound.first = ib[0]; integer_bound.second = ib[1];
			pair_maxdist_ratio = config["parameters"]["pair_maxdist_ratio"].get<double>();
			remove_distortionUp_threshold = config["parameters"]["remove_distortionUp_threshold"].get<double>();
			remove_threshold_decreasing_rate = config["parameters"]["remove_threshold_decreasing_rate"].get<double>();
			cone_num_penalty = config["parameters"]["cone_num_penalty"].get<double>();
			jump_remove_frequency = config["parameters"]["jump_remove_frequency"].get<int>();
			gurobi_MaxVarNum = config["parameters"]["gurobi_MaxVarNum"].get<int>();
			initConesNum = config["parameters"]["initConesNum"].get<int>();
			initial_cone_method = config["method"]["initial_cone_method"].get<int>();
			add_cone_method = config["method"]["add_cone_method"].get<int>();
			eliminate_h = config["method"]["eliminate_h"].get<bool>();
			gurobi_log = config["debug"]["gurobi_log"].get<bool>();
			iteration_info = config["debug"]["iteration_info"].get<bool>();

			std::string objPath = global_dir + "data/" + obj_name + ".obj";
			readmesh(objPath);
			has_boundary = false;
			for (auto v : mesh.vertices())
			{
				if (v.is_boundary())
				{
					has_boundary = true;
					break;
				}
			}
			dprintbug(!is_highgenus, "high genus code is not supported");
			gN = 0;

			timeFunc.begin("total");
			timeFunc.begin("init");
			init();
			timeFunc.end("init");
			timeFunc.end("total");
		}
		void addCones(bool isInit);
		std::vector<int> searchVariableCones(int newConeNum);
		std::vector<int> searchChangableCones(int newConeNum);
		bool updateEnergyAndVH(std::vector<int> &cl, std::vector<int> &ci);
		void remove_zero_cones(bool isFinal);
		int Calc_Gradient(int id, double& value);
		void moveCones();
		void relocateCones();
		void removeCones(bool is_final = false);
		void CholeskyUpdate(int id, bool ordinary2cone);
		void new_add_cone_method();
		int add_cone_num();
		double initial_distortion = 0;

		struct temp_info
		{
			temp_info(int id_, int time_, int iteration_, double distortion_, int coneSize_, int addnum_) :
				id(id_), time(time_), iteration(iteration_), distortion(distortion_), coneSize(coneSize_), addnum(addnum_) {}
			int id = 0;
			int time = 0;
			int iteration = 0;
			double distortion = 0;
			int coneSize = 0;
			int addnum = 0;
		};
		std::vector<temp_info> info_list;

		virtual void init(){}
		virtual void gurobiSolve(std::vector<int>& cl, int target_sum, bool no_constraint, std::vector<int> &integers) { }
		/*virtual std::pair<double, double> calcDistortion(std::vector<int>& cl, std::vector<int>& ci, cholmod_dense*& righthand)
		{
			return std::pair<double, double>();
		}*/
		virtual void updateUH(){}

		void pipeline();
		void highgenus_input();
		void setConesFromFile(std::string conetxt, bool updateEnergy = true);

		void get_u_and_cones(std::vector<double> &out_u, std::vector<std::pair<int, int>> &cones_id_and_angle, bool use_permutation = true);
		void write_u_and_cones(std::string path);
		void write_boundary_target(std::vector<std::pair<int, double>> conesbndtxt, std::string path);
		void write_info(std::string path);

		//auxiliary

		void printcholmodVec(cholmod_dense* vec, std::string info);
		void printSparseMatrix(cholmod_sparse* sm, std::string info);
		void printFactorL(cholmod_factor* factor, std::string info);
		void cholmod_sparse_to_eigen_matrix(cholmod_sparse* sm, MatrixXd& m);
		void cholmod_factor_to_eigen_matrix(cholmod_factor* factor, MatrixXd& l, MatrixXd& d);
		void printEigenMatrix(MatrixXd& m, std::string info);
		void printSparseMatrixEigenStyle(cholmod_sparse* sm, std::string info)
		{
			MatrixXd m;
			cholmod_sparse_to_eigen_matrix(sm, m);
			printEigenMatrix(m, info);
		}
		void printFactorEigenStyle(cholmod_factor* factor, std::string info)
		{
			MatrixXd l, d;
			cholmod_factor_to_eigen_matrix(factor, l, d);
			printEigenMatrix(l, std::string("l+") + info);
			printEigenMatrix(d, std::string("d+") + info);
			MatrixXd c = l * d * l.transpose();
			printEigenMatrix(c, std::string("c+") + info);
		}
	};


	class ZeroGenus : public IntConesMover
	{
	public:
		explicit ZeroGenus() {}
		~ZeroGenus() override {
			if (energycof)
			{
				delete energycof;
				energycof = nullptr;
			}
			cholmod_free_sparse(&laplacian, cm);
			cholmod_free_factor(&laplacian_factor, cm);
		}


	public:
		void init() override;
		void gurobiSolve(std::vector<int>& cl, int target_sum, bool has_constraint, std::vector<int>& integers) override;
		//std::pair<double, double> calcDistortion(std::vector<int>& cl, std::vector<int>& ci, cholmod_dense*& righthand) override;
		void updateUH() override;
	};
}