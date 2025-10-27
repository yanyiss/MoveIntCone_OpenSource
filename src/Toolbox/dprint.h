#pragma once
#include <iostream>
#include <iomanip>
#include <vector>
#include <map>
#include <Eigen/Dense>
std::ostream& operator << (std::ostream& os, const Eigen::MatrixXd &m);

template <class T>
std::ostream& operator << (std::ostream& os, const std::vector<T> &v) {
	for (auto itr : v) os << itr << " ";
	return os;
}

inline void dprintbug(bool expression, std::string info)
{
	if (!expression)
	{
		std::cerr << info << std::endl;
		exit(0);
	}
}

template <class T>
inline void dprinterror(const T &error) { std::cerr << error << std::endl; }

inline void dprint() { std::cout << "\n"; }

template <class T, class... Args>
static void dprint(const T info, const Args... rest)
{
	std::cout << info << " ";
	dprint(rest...);
}

template <class T, class... Args>
static void dprintwithprecision(const int pr, const T info, const Args... rest)
{
	std::cout << std::setprecision(pr);
	dprint(info, rest...);
}

#include <ctime>
class timeRecorder
{
public:
	timeRecorder() { timeKnots.push_back(clock()); }
	timeRecorder(const timeRecorder& tr) = delete;
	~timeRecorder() {}
public:
	std::vector<clock_t> timeKnots;
	std::map<std::string, std::pair<clock_t, clock_t>> timeMark;
public:
	inline void tog(bool if_discard_before = false)
	{
		if (if_discard_before)
			timeKnots.back() = clock();
		else
			timeKnots.push_back(clock());
	}
	void out(const std::string &info = "time:")
	{
		clock_t presentTime = clock();
		dprint(info, presentTime - timeKnots.back(), "ms");
		timeKnots.push_back(presentTime);
	}
	void sum(const std::string &info = "sum time:")
	{
		clock_t presentTime = clock();
		dprint(info, presentTime - timeKnots.front(), "ms");
		timeKnots.push_back(presentTime);
	}
	void begin(const std::string &info)
	{
		if (timeMark.find(info) == timeMark.end())
			timeMark.insert(std::make_pair(info, std::pair<clock_t, clock_t>(clock_t(0), clock_t(0))));
		timeMark[info].first = clock();
		tog();
	}
	void end(const std::string &info)
	{
		clock_t presentTime = clock();
		timeMark[info].second += presentTime - timeMark[info].first;
		timeKnots.push_back(presentTime);
	}
	clock_t mark(const std::string &info)
	{
		dprint(info, timeMark[info].second, "ms");
		return timeMark[info].second;
	}
};
