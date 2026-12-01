/**
 * \file path.cpp
 * \brief Path management Source
 *
 * @author Domenico Salvagnin dominiqs@gmail.com
 * 2013
 */

#ifdef _WIN32
#include <direct.h> //< for _getcwd, _mkdir
#define getcwd _getcwd
#else
#include <unistd.h> //< for getcwd
#include <sys/stat.h> //< for mkdir
#endif
#include <string.h>
#include <errno.h>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include <sstream>
#include <cctype>

#include "utils/path.h"
#include "utils/str_utils.h"


namespace dominiqs {

std::string getCwd()
{
	static const size_t DEFAULT_BUFFER_SIZE = 512;
	size_t size = DEFAULT_BUFFER_SIZE;
	while (true)
	{
		std::string s;
		char* buffer = (char*)malloc(size);
		if (getcwd(buffer, (int)size))
		{
			s = std::string(buffer);
			free(buffer);
			return s;
		}
		else
		{
			if (errno != ERANGE) return s;
			else size *= 2;
		}
		free(buffer);
	}
}

// All path handling below splits on '/'. Windows accepts '/' too, so turn its native '\'
// separators into '/' (otherwise e.g. getBasename() of "C:\dir\inst.mps" is the whole string).
static void normalizeSeparators(std::string& path)
{
#ifdef _WIN32
	std::replace(path.begin(), path.end(), '\\', '/');
#else
	(void)path;
#endif
}

void Path::read(const char* path)
{
	data = std::string(path);
	normalizeSeparators(data);
	cleanPath(data);
}

void Path::read(const std::string& path)
{
	data = path;
	normalizeSeparators(data);
	cleanPath(data);
}

Path Path::operator/(const std::string& chunk)
{
	Path ret(data);
	ret /= chunk;
	return ret;
}

void Path::operator/=(const std::string& chunk)
{
	if (chunk.size())
	{
		if ((chunk[0] == '/') || (data.size() == 0)) data += chunk;
		else data += "/" + chunk;
		cleanPath(data);
	}
}

#ifdef _WIN32
static int makeDir(const std::string& path) { return ::_mkdir(path.c_str()); }
#else
static int makeDir(const std::string& path) { return ::mkdir(path.c_str(), 0777); }
#endif

void Path::mkdir(bool recursive)
{
	if (data.empty()) return;
	if (!recursive)
	{
		int res = makeDir(data);
		if (res && (errno != EEXIST)) throw std::runtime_error(strerror(errno));
		return;
	}
	else
	{
		std::string::size_type index = 1;
		while (true)
		{
			std::string::size_type found = data.find_first_of('/', index);
			std::string token = data.substr(0, found);
			int res = makeDir(token);
			if (res && (errno != EEXIST)) throw std::runtime_error(strerror(errno));
			if (found == std::string::npos || found == (data.size() - 1)) return;
			index = found + 1;
		}
	}
}

bool Path::isEmpty() const
{
	return data.empty();
}

bool Path::isAbsolute() const
{
	if (isEmpty()) return false;
	if (data[0] == '/') return true;
	// Windows drive-letter path, e.g. "C:/..." or "C:\\..."
	if (data.size() >= 2 && std::isalpha((unsigned char)data[0]) && data[1] == ':') return true;
	return false;
}

bool Path::isRelative() const
{
	return (!isEmpty() && !isAbsolute());
}

std::string Path::getAbsolutePath() const
{
	if (isAbsolute()) return data;
	// if path is relative, use current working dir to build absolute path
	std::string apath = getCwd() + "/" + data;
	cleanPath(apath);
	return apath;
}

std::string Path::getBasename() const
{
	if (isEmpty()) return std::string("");
	std::string::size_type start = data.find_last_of("/");
	if (start == std::string::npos) return data;
	return std::string(data.begin() + start + 1, data.end());
}

void Path::cleanPath(std::string& path) const
{
	if (isEmpty()) return;
	bool hasRoot = (path[0] == '/');
	// tokenize
	std::vector<std::string> tokens = split<std::string>(path, "/");
	// sanity check
	if (hasRoot && tokens.size() && (*tokens.begin()) == std::string("..")) throw std::runtime_error(std::string("Bad path: ") + data);
	// remove single dots
	tokens.erase(std::remove_if(tokens.begin(), tokens.end(), [](const std::string& s) { return (s == std::string(".")); }), tokens.end());
	// remove double dots
	auto itr = std::find_if(tokens.begin(), tokens.end(), [](const std::string& s) { return (s != std::string("..")); });
	auto end = tokens.end();
	while (itr != end)
	{
		if (*itr == std::string(".."))
		{
			auto tmp = itr++;
			--tmp;
			if (*tmp != std::string(".."))
			{
				tmp = tokens.erase(tmp);
				tmp = tokens.erase(tmp);
			}
		}
		else ++itr;
	}
	// rebuild string
	std::ostringstream out;
	if (hasRoot) out << "/";
	itr = tokens.begin();
	end = tokens.end();
	while (itr != end)
	{
		out << *itr++;
		if (itr != end) out << "/";
	}
	path = out.str();
}

std::string getProbName(const std::string& fileName, const std::vector<std::string>& exts)
{
	std::string probName = Path(fileName).getBasename();
	for (const std::string& ext: exts)
	{
		if (ends_with(probName, ext)) probName.resize(probName.size() - ext.size());
	}
	return probName;
}

std::string getProbName(const std::string& fileName)
{
	std::vector<std::string> exts;
	exts.push_back(".gz");
	exts.push_back(".bz2");
	exts.push_back(".mps");
	exts.push_back(".lp");
	return getProbName(fileName, exts);
}

} // namespace dominiqs
