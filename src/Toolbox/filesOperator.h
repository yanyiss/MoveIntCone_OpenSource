#pragma once
#include <string>
#include <vector>
#include <io.h>
void getFiles(std::string path, std::vector<std::string>& files);

template <typename scalar>
bool read_data_from_txt(std::vector<scalar>& data, std::string& data_name)
{
	std::ifstream file_reader;
	file_reader.open(data_name, std::ios::in);
	if (!file_reader.good())
		return false;
	char line[1024] = { 0 };
	scalar temp;
	data.clear();
	while (file_reader.getline(line, sizeof(line)))
	{
		std::stringstream num(line);
		num >> temp;
		data.push_back(temp);
	}
	file_reader.close();
	return true;
}

template <typename scalar1, typename scalar2>
bool write_data_to_txt(std::vector<std::pair<scalar1, scalar2>>& data, std::string& data_name)
{
	std::ofstream file_writer;
	file_writer.open(data_name);
	if (file_writer.fail()) {
		return false;
	}
	file_writer << std::scientific << std::setprecision(12);
	for (auto& s : data)
	{
		file_writer << s.first << " " << s.second << "\n";
	}
	file_writer.close();
	return true;
}
template <typename scalar1, typename scalar2>
bool read_data_from_txt(std::vector<std::pair<scalar1, scalar2>>& data, std::string& data_name)
{
	std::ifstream file_reader;
	file_reader.open(data_name, std::ios::in);
	if (!file_reader.good())
		return false;
	char line[1024] = { 0 };
	scalar1 temp1;
	scalar2 temp2;
	int ii = 0;
	data.clear();
	while (file_reader.getline(line, sizeof(line)))
	{
		std::stringstream num(line);
		num >> temp1 >> temp2;
		data.emplace_back(temp1, temp2);
	}
	file_reader.close();
	return true;
}

template <typename scalar>
bool write_data_to_txt(std::vector<scalar>& data, std::string& data_name)
{
	std::ofstream file_writer;
	file_writer.open(data_name);
	if (file_writer.fail()) {
		return false;
	}
	file_writer << std::scientific << std::setprecision(12);
	for (auto& s : data)
	{
		file_writer << s << "\n";
	}
	file_writer.close();
	return true;
}

#include <iostream>
#include <filesystem>

namespace fs = std::filesystem;

bool createDirectoryIfMissing(const std::string& dirName);
