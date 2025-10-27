#pragma once
#include "..\src\Toolbox\dprint.h"
#include "cholmod.h"

namespace MoveIntCones
{
	class cholesky_update_info
	{
	public:
		cholesky_update_info(){ }
		cholesky_update_info(cholmod_sparse* unsym_complex_mat) { initialize(unsym_complex_mat); }
		~cholesky_update_info() {}
	public:
		std::vector<std::vector<std::pair<int, double>>> backup;
		std::vector<std::vector<std::pair<int, double>>> data;

		void initialize(cholmod_sparse* unsym_complex_mat);
		void start() { data = backup; }
		void swap(int ith, int jth);
		
	};
}