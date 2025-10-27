#include "cholesky_update_info.h"
#include <vector>
#include <algorithm>
namespace MoveIntCones
{
	void cholesky_update_info::initialize(cholmod_sparse* unsym_complex_mat)
	{
		if (unsym_complex_mat->packed)
		{
			int n = unsym_complex_mat->ncol;
			int* pp = (int*)unsym_complex_mat->p;
			int* ii = (int*)unsym_complex_mat->i;
			double* xx = (double*)unsym_complex_mat->x;
			backup.reserve(n);
			for (int i = 0; i < n; ++i)
			{
				std::vector<std::pair<int, double>> column;
				column.reserve(pp[i + 1] - pp[i]);
				for (int id = pp[i]; id < pp[i + 1]; ++id)
				{
					column.emplace_back(ii[id], xx[id]);
				}
                std::sort(column.begin(), column.end(),
                    [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
                        return a.first < b.first;
                    });
				backup.push_back(std::move(column));
			}
		}
		else
		{
			dprint("unpacked is not implemented");
			exit(0);
		}
	}

	void cholesky_update_info::swap(int ith, int jth)
	{
        auto find_in_data = [&](int colid, int target) {
            return std::find_if(data[colid].begin(), data[colid].end(), [target](const auto& d) {
                return d.first == target;
                });
            };
        auto sort_column = [&](int colid) {
            std::sort(
                data[colid].begin(),
                data[colid].end(),
                [](const auto& a, const auto& b) {
                    return a.first < b.first;  
                }
            );
            };
        auto check = [&](int id, std::vector<std::pair<int, double>>::iterator& r)
            {
                if (r == data[id].end())
                {
                    dprint("find fail");
                    exit(0);
                }
            };
        size_t ir = 0, jr = 0, size = 0;
        auto& icol = data[ith];
        auto& jcol = data[jth];
        while (ir < icol.size() && jr < jcol.size()) {
            if (icol[ir].first < jcol[jr].first) {
                auto ter = find_in_data(icol[ir].first, ith);
                check(icol[ir].first, ter);
                ter->first = jth;
                sort_column(icol[ir].first);
                ++ir;
            }
            else if (icol[ir].first > jcol[jr].first) {
                auto ter = find_in_data(jcol[jr].first, jth);
                check(jcol[jr].first, ter);
                ter->first = ith;
                sort_column(jcol[jr].first);
                ++jr;
            }
            else { 
                auto iter = find_in_data(icol[ir].first, ith);
                auto jter = find_in_data(jcol[jr].first, jth);
                check(icol[ir].first, iter);
                check(jcol[jr].first, jter);
                std::swap(*iter, *jter);
                ++ir;
                ++jr;
            }
            ++size;
        }
        while (ir < icol.size())
        {
            auto ter = find_in_data(icol[ir].first, ith);
            check(icol[ir].first, ter);
            ter->first = jth;
            sort_column(icol[ir].first);
            ++ir; ++size;
        }
        while (jr < jcol.size())
        {
            auto ter = find_in_data(jcol[jr].first, jth);
            check(jcol[jr].first, ter);
            ter->first = ith;
            sort_column(jcol[jr].first);
            ++jr; ++size;
        }
        std::swap(data[ith], data[jth]);
	}
}